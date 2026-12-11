#include "testkit.hpp"

#include "drain/receipts.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {

// Dispersion-free two-phase diversion: the inlet feeds both outlet reaches
// directly, phase one favors A, phase two favors B, and the same uncertain
// injected mass competes between the two receivers under one commitment.
const char* diversion = R"(drainage 1
run 1 0.4 500000
node feed inlet
node A outlet
node B outlet
reach ra feed A 40 0.2 1 0
reach rb feed B 40 0.2 1 0
commitment 13 15
phase 4
flow ra 1.5
flow rb 0.5
bound feed 0.8 1.2
end
phase 8
flow ra 0.5
flow rb 1.5
bound feed 0.9 1.1
end
)";

// Same diversion with a deterministic third phase and a seeded reach, to keep
// the deterministic supply and the initial inventory out of the commitment.
const char* mixed = R"(drainage 1
run 1 0.4 500000
node feed inlet
node A outlet
node B outlet
reach ra feed A 40 0.2 1 0
reach rb feed B 40 0.2 1 0
initial ra uniform 3
commitment 15 17
phase 4
flow ra 1.5
flow rb 0.5
bound feed 0.8 1.2
end
phase 8
flow ra 0.5
flow rb 1.5
bound feed 0.9 1.1
end
phase 10
flow ra 1
flow rb 1
supply feed 0.5
end
)";

std::string replacing(std::string input, const std::string& from, const std::string& to) {
    const auto index = input.find(from);
    check::truth(index != std::string::npos, "test fixture must contain " + from);
    return input.replace(index, from.size(), to);
}

// Independent plug-flow bookkeeping for the dispersion-free diversion. Each
// branch is a plug-flow reach of volume 0.2; a branch that keeps flowing
// flushes everything, a branch at the final end keeps one reach volume.
struct Transfer {
    double a1A, a1B, s1;
    double a2A, a2B, s2;
};

Transfer reference_transfer(bool flushed) {
    const double volume = 0.2;
    const double t = 4;
    const double w2 = (0.5 + 1.5) * t;
    Transfer r{};
    r.a1A = 1.5 / 2.0;  // phase 1 residue flushes during the later phases
    r.a1B = 0.5 / 2.0;
    r.s1 = 0;
    if (flushed) {
        r.a2A = 0.5 / 2.0;  // a flushing third phase also clears phase 2
        r.a2B = 1.5 / 2.0;
        r.s2 = 0;
    } else {
        r.a2A = 0.5 * (t - volume / 0.5) / w2;
        r.a2B = 1.5 * (t - volume / 1.5) / w2;
        r.s2 = 2 * volume / w2;
    }
    return r;
}

// Independent range solve on the two-segment committed polytope: box windows
// intersected with the shared total band, optimized over its vertices.
std::pair<double, double> reference_range(double w1, double w2, double l1, double u1,
                                          double l2, double u2, double tlo, double thi) {
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    const double first[] = {l1, u1, tlo - l2, tlo - u2, thi - l2, thi - u2};
    for (const double m1 : first) {
        const double second[] = {l2, u2, tlo - m1, thi - m1};
        for (const double m2 : second) {
            if (m1 < l1 - 1e-9 || m1 > u1 + 1e-9 || m2 < l2 - 1e-9 || m2 > u2 + 1e-9) {
                continue;
            }
            const double sum = m1 + m2;
            if (sum < tlo - 1e-9 || sum > thi + 1e-9) {
                continue;
            }
            const double value = w1 * m1 + w2 * m2;
            low = std::min(low, value);
            high = std::max(high, value);
        }
    }
    check::truth(low <= high, "reference polytope must be feasible");
    return {low, high};
}

void check_witness(const drain::ReceiptRanges& ranges, const drain::Witness& w,
                   const std::string& what) {
    check::truth(w.masses.size() == ranges.segments.size(), what + ": witness covers every segment");
    for (drain::Index i = 0; i < w.masses.size(); ++i) {
        const auto& segment = ranges.segments[i];
        check::truth(w.masses[i] >= segment.low - 1e-9 && w.masses[i] <= segment.high + 1e-9,
                     what + ": witness respects the segment window");
    }
    check::truth(w.total >= ranges.commitment_low - 1e-9 &&
                 w.total <= ranges.commitment_high + 1e-9,
                 what + ": witness total stays inside the commitment");
    check::close(w.received + w.residual, ranges.initial + w.total, 1e-5,
                 what + ": both outlets plus the unknown residual close one feasible injection");
}

void check_all_witnesses(const drain::ReceiptRanges& ranges) {
    for (const auto& outlet : ranges.outlets) {
        check_witness(ranges, outlet.low_witness, "outlet lower");
        check_witness(ranges, outlet.high_witness, "outlet upper");
    }
    check_witness(ranges, ranges.sum_low_witness, "sum lower");
    check_witness(ranges, ranges.sum_high_witness, "sum upper");
    check_witness(ranges, ranges.residual_low_witness, "residual lower");
    check_witness(ranges, ranges.residual_high_witness, "residual upper");
}

void diversion_endpoints() {
    const auto scenario = check::parse(diversion);
    const auto ranges = drain::receipt_ranges(scenario);
    const auto ref = reference_transfer(false);
    check::truth(ranges.segments.size() == 2 && ranges.outlets.size() == 2, "two segments, two outlets");
    check::close(ranges.deterministic, 0, 0, "no deterministic supply in the diversion");
    check::close(ranges.initial, 0, 0, "no initial inventory in the diversion");

    // Transfer coefficients against the dispersion-free bookkeeping.
    check::close(ranges.segments[0].to_outlet[0], ref.a1A, 1e-6, "phase 1 fraction to A");
    check::close(ranges.segments[0].to_outlet[1], ref.a1B, 1e-6, "phase 1 fraction to B");
    check::close(ranges.segments[0].stored, ref.s1, 1e-9, "phase 1 flushes completely");
    check::close(ranges.segments[1].to_outlet[0], ref.a2A, 1e-6, "phase 2 fraction to A");
    check::close(ranges.segments[1].to_outlet[1], ref.a2B, 1e-6, "phase 2 fraction to B");
    check::close(ranges.segments[1].stored, ref.s2, 1e-6, "phase 2 leaves one reach volume");

    // Every reported endpoint within 1% of the total mass of the independent solve.
    const double l1 = ranges.segments[0].low, u1 = ranges.segments[0].high;
    const double l2 = ranges.segments[1].low, u2 = ranges.segments[1].high;
    check::close(l1, 6.4, 1e-12, "segment 1 window from concentration times water");
    check::close(u2, 8.8, 1e-12, "segment 2 window from concentration times water");
    const double tol = 0.01 * ranges.commitment_high;
    const auto expect_a = reference_range(ref.a1A, ref.a2A, l1, u1, l2, u2, 13, 15);
    const auto expect_b = reference_range(ref.a1B, ref.a2B, l1, u1, l2, u2, 13, 15);
    const auto expect_sum = reference_range(ref.a1A + ref.a1B, ref.a2A + ref.a2B, l1, u1, l2, u2, 13, 15);
    const auto expect_res = reference_range(ref.s1, ref.s2, l1, u1, l2, u2, 13, 15);
    check::close(ranges.outlets[0].low, expect_a.first, tol, "outlet A lower endpoint");
    check::close(ranges.outlets[0].high, expect_a.second, tol, "outlet A upper endpoint");
    check::close(ranges.outlets[1].low, expect_b.first, tol, "outlet B lower endpoint");
    check::close(ranges.outlets[1].high, expect_b.second, tol, "outlet B upper endpoint");
    check::close(ranges.sum_low, expect_sum.first, tol, "combined lower endpoint");
    check::close(ranges.sum_high, expect_sum.second, tol, "combined upper endpoint");
    check::close(ranges.residual_low, expect_res.first, tol, "residual lower endpoint");
    check::close(ranges.residual_high, expect_res.second, tol, "residual upper endpoint");
    check::close(expect_a.second, 7.47, 1e-12, "independent A upper value");
    check::close(expect_b.second, 7.835, 1e-12, "independent B upper value");

    // The two upper bounds come from different feasible inflows.
    check::truth(!ranges.joint_upper, "competing diversions cannot hold both upper bounds");
    const auto& wa = ranges.outlets[0].high_witness.masses;
    const auto& wb = ranges.outlets[1].high_witness.masses;
    check::truth(std::abs(wa[0] - wb[0]) > 0.5 || std::abs(wa[1] - wb[1]) > 0.5,
                 "upper witnesses use different feasible inflows");
    check::close(wa[0], 7.8, 1e-9, "A upper pushes mass into phase 1");
    check::close(wb[1], 8.6, 1e-9, "B upper pushes mass into phase 2");

    // No segment is individually determined here; projections are genuine.
    check::truth(!ranges.segments[0].determined && !ranges.segments[1].determined,
                 "both segments remain free");
    check::close(ranges.segments[0].feasible_low, 6.4, 1e-9, "segment 1 projection low");
    check::close(ranges.segments[0].feasible_high, 7.8, 1e-9, "segment 1 projection high");
    check::close(ranges.segments[1].feasible_low, 7.2, 1e-9, "segment 2 projection low");
    check::close(ranges.segments[1].feasible_high, 8.6, 1e-9, "segment 2 projection high");
    check_all_witnesses(ranges);
}

void loose_commitment_is_joint() {
    const auto scenario = check::parse(replacing(diversion, "commitment 13 15", "commitment 10 20"));
    const auto ranges = drain::receipt_ranges(scenario);
    check::truth(ranges.joint_upper, "a loose commitment lets both upper bounds hold together");
    for (const auto& outlet : ranges.outlets) {
        check::close(outlet.high_witness.masses[0], 9.6, 1e-9, "joint upper uses full phase 1 window");
        check::close(outlet.high_witness.masses[1], 8.8, 1e-9, "joint upper uses full phase 2 window");
    }
    check_all_witnesses(ranges);
}

void pinned_segment_is_determined() {
    const auto scenario = check::parse(replacing(diversion, "bound feed 0.9 1.1", "bound feed 1.075 1.075"));
    const auto ranges = drain::receipt_ranges(scenario);
    check::truth(ranges.segments[1].determined, "a point measurement determines its own segment");
    check::truth(ranges.segments[0].determined, "the commitment pins the other segment against it");
    check::close(ranges.segments[0].feasible_low, 6.4, 1e-9, "pinned projection low");
    check::close(ranges.segments[0].feasible_high, 6.4, 1e-9, "pinned projection high");
    check::close(ranges.segments[1].feasible_low, 8.6, 1e-9, "point projection low");
    check::close(ranges.segments[1].feasible_high, 8.6, 1e-9, "point projection high");
    check::close(ranges.outlets[0].low, ranges.outlets[0].high, 1e-9, "collapsed range for A");
    check::close(ranges.outlets[1].low, ranges.outlets[1].high, 1e-9, "collapsed range for B");
    check::close(ranges.outlets[0].low, 6.735, 1e-6, "collapsed value for A");
    check::truth(ranges.joint_upper, "a single feasible inflow is trivially joint");
    check_all_witnesses(ranges);
}

void contradictory_measurements_are_rejected() {
    // Lower bounds alone already exceed the committed total.
    auto too_much = replacing(diversion, "bound feed 0.8 1.2", "bound feed 1.2 1.3");
    too_much = replacing(too_much, "bound feed 0.9 1.1", "bound feed 1.2 1.3");
    check::raises<drain::ConfigError>(
        [&] { drain::receipt_ranges(check::parse(too_much)); }, "contradict");
    // Upper bounds cannot reach the committed minimum total.
    auto too_little = replacing(diversion, "bound feed 0.8 1.2", "bound feed 0.5 0.6");
    too_little = replacing(too_little, "bound feed 0.9 1.1", "bound feed 0.5 0.6");
    check::raises<drain::ConfigError>(
        [&] { drain::receipt_ranges(check::parse(too_little)); }, "contradict");
}

void invalid_records_are_rejected() {
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "bound feed 0.8 1.2", "bound feed 1.2 0.8")); }, "bounds");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "commitment 13 15", "commitment 15 13")); }, "range");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "commitment 13 15\n", "")); }, "commitment");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "commitment 13 15", "commitment 13 15\ncommitment 13 15")); },
        "already");
    check::raises<drain::ConfigError>([] {
        auto text = replacing(diversion, "bound feed 0.8 1.2", "supply feed 1");
        check::parse(replacing(text, "bound feed 0.9 1.1", "supply feed 1")); }, "bounded");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "bound feed 0.8 1.2", "bound feed 0.8 1.2\nsupply feed 1")); },
        "unique");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "bound feed 0.8 1.2", "bound A 0.8 1.2")); }, "inlet");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "bound feed 0.8 1.2", "bound feed 0.8")); }, "fields");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "flow ra 1.5", "commitment 13 15\nflow ra 1.5")); },
        "inside phase");
    check::raises<drain::ConfigError>([] {
        check::parse(replacing(diversion, "end\nphase 8", "end\ncommitment 13 15\nphase 8")); },
        "phase blocks");
}

void narrowed_interval_stays_compatible() {
    const auto wide = drain::receipt_ranges(check::parse(diversion));
    const auto narrowed = drain::receipt_ranges(
        check::parse(replacing(diversion, "bound feed 0.9 1.1", "bound feed 0.95 1.05")));
    const auto inside = [](double low, double high, double outer_low, double outer_high) {
        return low >= outer_low - 1e-9 && high <= outer_high + 1e-9;
    };
    for (drain::Index o = 0; o < wide.outlets.size(); ++o) {
        check::truth(inside(narrowed.outlets[o].low, narrowed.outlets[o].high,
                            wide.outlets[o].low, wide.outlets[o].high),
                     "narrowed outlet range stays inside the earlier one");
    }
    check::truth(inside(narrowed.sum_low, narrowed.sum_high, wide.sum_low, wide.sum_high),
                 "narrowed combined range stays inside");
    check::truth(inside(narrowed.residual_low, narrowed.residual_high,
                        wide.residual_low, wide.residual_high),
                 "narrowed residual range stays inside");
    check::truth(narrowed.outlets[1].high < wide.outlets[1].high,
                 "narrowing phase 2 lowers the B upper bound");
    // The still-valid total evidence is honored by every narrowed witness.
    check_all_witnesses(narrowed);
    // And the narrowed endpoints still match the independent solve.
    const auto ref = reference_transfer(false);
    const double tol = 0.01 * narrowed.commitment_high;
    const auto expect_b = reference_range(ref.a1B, ref.a2B, 6.4, 9.6, 7.6, 8.4, 13, 15);
    check::close(narrowed.outlets[1].low, expect_b.first, tol, "narrowed B lower endpoint");
    check::close(narrowed.outlets[1].high, expect_b.second, tol, "narrowed B upper endpoint");
    check::close(expect_b.second, 7.74, 1e-12, "independent narrowed B upper value");
}

void deterministic_supply_and_initial_stay_outside() {
    const auto scenario = check::parse(mixed);
    const auto ranges = drain::receipt_ranges(scenario);
    const auto ref = reference_transfer(true);
    check::close(ranges.deterministic, 2, 1e-9, "deterministic third phase supply");
    check::close(ranges.initial, 0.6, 1e-12, "seeded reach inventory");
    check::close(ranges.segments[0].to_outlet[0], ref.a1A, 1e-6, "flushed phase 1 to A");
    check::close(ranges.segments[1].to_outlet[0], ref.a2A, 1e-6, "flushed phase 2 to A");
    check::close(ranges.segments[1].to_outlet[1], ref.a2B, 1e-6, "flushed phase 2 to B");
    check::close(ranges.segments[1].stored, 0, 1e-9, "third phase flushes the residue");
    const double tol = 0.01 * ranges.commitment_high;
    const auto expect_a = reference_range(ref.a1A, ref.a2A, 6.4, 9.6, 7.2, 8.8, 13, 15);
    const auto expect_b = reference_range(ref.a1B, ref.a2B, 6.4, 9.6, 7.2, 8.8, 13, 15);
    check::close(ranges.outlets[0].low, 1.5 + expect_a.first, tol, "shifted A lower endpoint");
    check::close(ranges.outlets[0].high, 1.5 + expect_a.second, tol, "shifted A upper endpoint");
    check::close(ranges.outlets[1].low, 0.9 + expect_b.first, tol, "shifted B lower endpoint");
    check::close(ranges.outlets[1].high, 0.9 + expect_b.second, tol, "shifted B upper endpoint");
    check::close(ranges.sum_low, 2.4 + 13.6, tol, "shifted combined lower endpoint");
    check::close(ranges.sum_high, 2.4 + 15, tol, "shifted combined upper endpoint");
    check::close(ranges.residual_low, 0.2, 1e-6, "deterministic residue low");
    check::close(ranges.residual_high, 0.2, 1e-6, "deterministic residue high");
    check::truth(!ranges.joint_upper, "deterministic offset keeps the bounds competing");
    check_all_witnesses(ranges);
}

void deterministic_input_keeps_the_ordinary_report() {
    auto text = replacing(diversion, "commitment 13 15\n", "");
    text = replacing(text, "bound feed 0.8 1.2", "supply feed 1");
    text = replacing(text, "bound feed 0.9 1.1", "supply feed 1");
    const auto scenario = check::parse(text);
    check::truth(!scenario.committed(), "no commitment without bounded measurements");
    const auto result = drain::rehearse(scenario);
    check::truth(check::report(scenario, result).find("drainage-report,1") == 0,
                 "deterministic input keeps the ordinary report");
    check::raises<drain::ConfigError>([] { drain::rehearse(check::parse(diversion)); },
                                      "commitment");
    check::raises<drain::ConfigError>([] {
        const auto committed_scenario = check::parse(diversion);
        drain::require_comparable(committed_scenario, committed_scenario);
    }, "deterministic");
}

void report_layout() {
    const auto scenario = check::parse(diversion);
    const auto ranges = drain::receipt_ranges(scenario);
    std::ostringstream stream;
    drain::write_receipts(stream, scenario, ranges);
    const auto text = stream.str();
    check::truth(text.find("drainage-receipts,1\n") == 0, "receipts header");
    check::truth(text.find("commitment,13,15,0,0\n") != std::string::npos, "commitment row");
    check::truth(text.find("segment,4,feed,6.4,9.6,6.4,7.8,free\n") != std::string::npos,
                 "first segment projection row");
    check::truth(text.find("segment,8,feed,7.2,8.8,7.2,8.6,free\n") != std::string::npos,
                 "second segment projection row");
    check::truth(text.find("joint,upper,separate\n") != std::string::npos,
                 "separate upper bounds are visible");
    check::truth(text.find("sum,outlets,") != std::string::npos, "combined range row");
    check::truth(text.find("residual,") != std::string::npos, "residual range row");
    check::truth(text.find("witness,A,upper,15,") != std::string::npos,
                 "upper witness honors the committed total");
    const auto lines = std::count(text.begin(), text.end(), '\n');
    check::truth(lines == 24, "report row count");
    std::size_t witness_rows = 0;
    for (std::size_t at = text.find("\nwitness,"); at != std::string::npos;
         at = text.find("\nwitness,", at + 1)) {
        ++witness_rows;
    }
    check::truth(witness_rows == 8, "one witness row per reported bound");
    const auto pinned = check::parse(replacing(diversion, "bound feed 0.9 1.1", "bound feed 1.075 1.075"));
    std::ostringstream pinned_stream;
    drain::write_receipts(pinned_stream, pinned, drain::receipt_ranges(pinned));
    check::truth(pinned_stream.str().find(",determined\n") != std::string::npos,
                 "determined segments are marked");
}

} // namespace

int main() {
    return check::main_of([] {
        diversion_endpoints();
        loose_commitment_is_joint();
        pinned_segment_is_determined();
        contradictory_measurements_are_rejected();
        invalid_records_are_rejected();
        narrowed_interval_stays_compatible();
        deterministic_supply_and_initial_stay_outside();
        deterministic_input_keeps_the_ordinary_report();
        report_layout();
        std::cout << "PASS committed inlet measurements, receipt ranges and witnesses\n";
    });
}
