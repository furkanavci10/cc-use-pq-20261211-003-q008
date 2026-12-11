#include "drain/commission.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <ostream>
#include <queue>
#include <utility>

namespace drain {
namespace {

constexpr double unreachable = std::numeric_limits<double>::infinity();

Field travel_times(const Scenario& scenario, const Phase& phase, Index source) {
    using Choice = std::pair<double, Index>;
    std::priority_queue<Choice, std::vector<Choice>, std::greater<Choice>> pending;
    Field times(scenario.nodes.size(), unreachable);
    times[source] = 0;
    pending.emplace(0, source);
    while (!pending.empty()) {
        const auto item = pending.top();
        pending.pop();
        const Index node = item.second;
        if (item.first != times[node]) {
            continue;
        }
        for (const auto r : scenario.nodes[node].outgoing) {
            const double flow = phase.flow[r];
            if (flow <= 0) {
                continue;
            }
            const auto& reach = scenario.reaches[r];
            const double delay = reach.area * reach.length / flow;
            const double candidate = item.first + delay;
            if (candidate < times[reach.to]) {
                times[reach.to] = candidate;
                pending.emplace(candidate, reach.to);
            }
        }
    }
    return times;
}

void fill_external(const Scenario& scenario, const Phase& phase, HydraulicForecast& summary) {
    Field fastest(scenario.nodes.size(), unreachable);
    std::vector<Index> candidates(scenario.nodes.size(), 0);
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (scenario.nodes[i].role != Role::inlet) {
            continue;
        }
        const auto times = travel_times(scenario, phase, i);
        for (Index n = 0; n < times.size(); ++n) {
            if (std::isfinite(times[n])) {
                fastest[n] = std::min(fastest[n], times[n]);
                ++candidates[n];
            }
        }
    }
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (scenario.nodes[i].role == Role::outlet) {
            summary.outlet_times.push_back({i, fastest[i], candidates[i]});
        }
    }
}

void water_totals(const Scenario& scenario, const Phase& phase, HydraulicForecast& summary) {
    for (Index r = 0; r < scenario.reaches.size(); ++r) {
        const auto& edge = scenario.reaches[r];
        const auto q = phase.flow[r];
        const auto duration = summary.end - summary.start;
        if (q == 0) {
            summary.stagnant.push_back(r);
        }
        if (scenario.nodes[edge.from].role == Role::inlet) {
            summary.water_in += q * duration;
        }
        if (scenario.nodes[edge.to].role == Role::outlet) {
            summary.water_out += q * duration;
        }
    }
}

Index minimum_steps(double duration, double step) {
    if (std::isinf(step)) {
        return 1;
    }
    const auto count = std::ceil(duration / step);
    const auto limit = static_cast<double>(std::numeric_limits<Index>::max() / 2);
    return count > limit ? std::numeric_limits<Index>::max() : std::max(static_cast<Index>(count), Index{1});
}

} // namespace

std::vector<HydraulicForecast> forecast(const Scenario& scenario) {
    std::vector<HydraulicForecast> phases;
    const Operator transport(scenario);
    double start = 0;
    for (const auto& phase : scenario.phases) {
        HydraulicForecast summary{};
        summary.start = start;
        summary.end = phase.end;
        summary.stable_step = transport.step_limit(phase);
        summary.minimum_steps = minimum_steps(phase.end - start, summary.stable_step);
        water_totals(scenario, phase, summary);
        fill_external(scenario, phase, summary);
        phases.push_back(std::move(summary));
        start = phase.end;
    }
    return phases;
}

void write_forecast(std::ostream& out, const Scenario& scenario,
                    const std::vector<HydraulicForecast>& phases) {
    out.imbue(std::locale::classic());
    out << std::setprecision(15) << "hydraulic-plan,1\n";
    out << "PHASES,start,end,water_in,water_out,step_limit,minimum_steps,stagnant_reaches\n";
    for (const auto& phase : phases) {
        out << "phase," << phase.start << ',' << phase.end << ',' << phase.water_in
            << ',' << phase.water_out << ',';
        if (std::isfinite(phase.stable_step)) {
            out << phase.stable_step;
        } else {
            out << "unbounded";
        }
        out << ',' << phase.minimum_steps << ',' << phase.stagnant.size() << '\n';
        for (auto edge : phase.stagnant) {
            out << "stagnant," << phase.start << ',' << scenario.reaches[edge].id << '\n';
        }
    }
    out << "PATHS,outlet,start,end,minimum_steady_transit,reachable_inlets\n";
    for (const auto& phase : phases) {
        for (const auto& outlet : phase.outlet_times) {
            out << "path," << scenario.nodes[outlet.outlet].id << ',' << phase.start
                << ',' << phase.end << ',';
            if (std::isfinite(outlet.seconds)) {
                out << outlet.seconds;
            } else {
                out << "unreachable";
            }
            out << ',' << outlet.sources << '\n';
        }
    }
}

} // namespace drain
