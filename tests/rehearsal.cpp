#include "testkit.hpp"

#include <algorithm>
#include <limits>

namespace {

drain::Scenario proof() {
    return check::parse(R"(drainage 1
run 0.17 0.4 50000
node feed inlet
node other inlet
node box junction
node A outlet
node B outlet
reach in feed box 60 1 1 0
reach in2 other box 40 1 1 0
reach left box A 48 1 1 0
reach right box B 48 1 1 0
site a left 0.5 0.5
site b right 0.75 0.5
site never right 0.75 7
initial in uniform 2
initial in2 uniform 3
initial left uniform 2.5
initial right uniform 2.5
phase 0.31
flow in 1
flow in2 1
flow left 0.75
flow right 1.25
supply feed 2
supply other 3
end
phase 0.72
flow in 0
flow in2 2
flow left 0
flow right 2
supply feed 0
supply other 5
end
phase 2
flow in 1
flow in2 1
flow left 1.5
flow right 0.5
supply feed 1
supply other 1
end
)");
}

void stages_and_mixing() {
    const auto s = proof();
    const auto result = drain::rehearse(s);
    check::truth(result.phases.size() == 3, "phase count");
    check::close(result.phases[0].end, 0.31, 0, "first boundary");
    check::close(result.phases[1].end, 0.72, 0, "second boundary");
    check::close(result.time, 2, 0, "final end");
    check::close(result.balance.initial, 10, 1e-13, "sum of starting stores");
    const auto& first = result.phases[0];
    check::close(first.totals[0].supplied, 2 * 0.31, 1e-13, "inlet 1 independent boundary integral");
    check::close(first.totals[1].supplied, 3 * 0.31, 1e-13, "inlet 2 independent boundary integral");
    check::close(first.totals[3].received, 0.75 * 2.5 * 0.31, 1e-13, "left branch steady invariant");
    check::close(first.totals[4].received, 1.25 * 2.5 * 0.31, 1e-13, "right branch steady invariant");
    check::close(first.balance.stored, 10, 1e-13, "steady state preserves storage");
    const auto& middle = result.phases[1];
    check::close(middle.totals[0].supplied, first.totals[0].supplied, 1e-14, "inlet shutoff");
    check::close(middle.totals[3].received, first.totals[3].received, 1e-14, "stagnant branch no outflow");
    check::truth(middle.totals[4].received > first.totals[4].received,
                 "other receiving channel continues during stop");
    check::close(middle.balance.supplied, 1.55 + 4.1, 1e-13, "phase changes quadrature across exact event");
    check::close(result.balance.supplied, 1.55 + 4.1 + 2.56, 1e-12, "three-stage total");
    check::close(result.balance.error, 0, 2e-12, "no mass lost through the junction");
    check::truth(result.totals[3].received > middle.totals[3].received, "restored branch discharges");
    check::truth(result.totals[2].supplied == 0 && result.totals[2].received == 0,
                 "junction not registered as an external source");
    drain::Index steps = 0;
    for (const auto& stage : result.phases) {
        steps += stage.steps;
        check::close(stage.balance.error, 0, 2e-12, "closure on each stage");
    }
    check::truth(steps == result.steps, "reported stage step counts sum");
    double inventory = 0;
    for (double reach : result.inventory) {
        inventory += reach;
    }
    check::close(inventory, result.balance.stored, 5e-13, "per-reach stores reconcile");
}

void sample_calendar() {
    const auto s = proof();
    const auto result = drain::rehearse(s);
    for (const auto& series : result.series) {
        check::close(series.readings.front().time, 0, 0, "calendar includes start");
        check::close(series.readings.back().time, 2, 0, "calendar includes last phase boundary");
        check::truth(series.readings.size() == 15, "calendar includes cadence and two internal boundaries");
        check::close(series.readings[1].time, 0.17, 0, "regular sample");
        check::close(series.readings[2].time, 0.31, 0, "off-cadence phase boundary");
        check::close(series.readings[6].time, 0.72, 0, "second off-cadence boundary");
        for (drain::Index i = 1; i < series.readings.size(); ++i) {
            const auto& old = series.readings[i - 1];
            const auto& now = series.readings[i];
            check::truth(now.time > old.time, "no duplicate time");
            check::truth(now.value >= 0, "optical value nonnegative");
        }
        check::truth(series.exposure > 4, "reported exposure integrates real time");
    }
    check::close(result.series[0].arrival, 0, 0, "already above threshold");
    check::close(result.series[2].arrival, -1, 0, "unreached threshold remains unknown");
}

void observer_between_centers() {
    auto s = proof();
    s.sites = {{"split-point", 0, s.reaches[0].width(), 3}};
    drain::Observer observer(s);
    auto state = drain::initial_field(s);
    observer.capture(0, state);
    state[0] = 0;
    state[1] = 8;
    observer.capture(2, state);
    state[0] = 8;
    state[1] = 0;
    observer.capture(4, state);
    check::raises<std::logic_error>([&] { observer.capture(4, state); }, "not increasing");
    const auto series = observer.take_series().front();
    check::close(series.readings[0].value, 2, 1e-15, "initial site interpolation");
    check::close(series.readings[1].value, 4, 1e-15, "linear interpolation between centers");
    check::close(series.maximum, 4, 1e-15, "sampled peak");
    check::close(series.maximum_time, 2, 1e-15, "earliest equal peak");
    check::close(series.arrival, 1, 1e-15, "linear threshold crossing between observations");
    check::close(series.exposure, 14, 1e-15, "trapezoid exposure");
}

void evidence_views() {
    const auto scenario = proof();
    const auto first = drain::rehearse(scenario);
    auto trial = scenario;
    trial.phases[1].flow[2] = 1;
    trial.phases[1].flow[3] = 1;
    drain::seal_network(trial);
    drain::require_comparable(scenario, trial);
    const auto second = drain::rehearse(trial);
    const auto compare = drain::compare(scenario, first, second);
    check::close(compare.baseline_closure, 0, 2e-12, "base closes");
    check::close(compare.alternative_closure, 0, 2e-12, "trial closes");
    check::close(compare.delivered_shift + compare.remaining_shift, 0, 2e-12,
                 "same injected mass and differing allocation");
    check::truth(compare.receipts[0].moved_so_far > 0.5 && compare.receipts[1].moved_so_far > 0.5,
                 "per-outlet phase difference survives report");
    check::truth(compare.stations.size() == scenario.sites.size(), "monitors in both cases");
    auto wrong = trial;
    wrong.sites[0].position = 0.55;
    check::raises<drain::ConfigError>([&] { drain::require_comparable(scenario, wrong); }, "monitoring sites");
    wrong = trial;
    wrong.phases[1].end = 0.73;
    check::raises<drain::ConfigError>([&] { drain::require_comparable(scenario, wrong); }, "phase boundaries");
    const auto report = check::report(scenario, first);
    check::truth(report == check::report(scenario, drain::rehearse(scenario)), "deterministic exchange report");
    check::truth(report.find("receipt,A,0.31,0.72,0,0") != std::string::npos,
                 "zero-flow phase explicitly attributed");
    check::truth(report.find("site,never,right,0.75,7,") != std::string::npos &&
        report.find(",unobserved,") != std::string::npos, "unknown arrival is visible");
    std::ostringstream output;
    drain::write_comparison(output, scenario, compare);
    check::truth(output.str().find("outlet,A,") != std::string::npos &&
        output.str().find("site,never,unobserved,unobserved,") != std::string::npos,
        "safe comparison keeps independent receipt and arrival evidence");
}

} // namespace

int main() {
    return check::main_of([] {
        stages_and_mixing();
        sample_calendar();
        observer_between_centers();
        evidence_views();
        std::cout << "PASS branched supplies, two diversions, monitoring and comparison\n";
    });
}
