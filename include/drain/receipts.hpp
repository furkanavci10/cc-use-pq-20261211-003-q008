#pragma once
#include "drain/engine.hpp"

#include <iosfwd>
#include <vector>

namespace drain {

// One bounded inlet measurement expressed as a committed mass window for a
// single (phase, inlet) segment, together with its feasible projection under
// the shared total mass commitment.
struct SegmentWindow {
    Index phase;
    Index inlet;
    double end;
    double low;
    double high;
    double feasible_low;
    double feasible_high;
    bool determined;
    std::vector<double> to_outlet;  // fraction of segment mass reaching each outlet
    double stored;                  // fraction of segment mass still stored at the end
};

// A feasible injection profile that attains one reported bound, with the
// implied whole-test accounting.
struct Witness {
    std::vector<double> masses;  // injected mass per segment, same order as segments
    double total;                // deterministic supply plus the segment masses
    double received;             // combined received mass over all outlets
    double residual;             // mass still stored at the end (unknown attribution)
};

struct OutletRange {
    Index node;
    double low;
    double high;
    Witness low_witness;
    Witness high_witness;
};

struct ReceiptRanges {
    double commitment_low;
    double commitment_high;
    double deterministic;  // mass injected by deterministic supplies
    double initial;        // initial inventory, kept out of the commitment
    std::vector<SegmentWindow> segments;
    std::vector<OutletRange> outlets;
    double sum_low;
    double sum_high;
    Witness sum_low_witness;
    Witness sum_high_witness;
    double residual_low;
    double residual_high;
    Witness residual_low_witness;
    Witness residual_high_witness;
    // True when every outlet upper bound is attained by one common feasible
    // inflow; false means the individual upper bounds come from different
    // feasible inflows and cannot be signed off simultaneously.
    bool joint_upper;
};

ReceiptRanges receipt_ranges(const Scenario& scenario);
void write_receipts(std::ostream& output, const Scenario& scenario, const ReceiptRanges& ranges);

} // namespace drain
