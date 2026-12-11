#include "drain/receipts.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace drain {
namespace {

constexpr double feasibility_tol = 1e-9;

struct SegmentWork {
    Index phase;
    Index inlet;
    double end;
    double low;
    double high;
    double water;
    std::vector<double> to_outlet;
    double stored;
};

double phase_water(const Scenario& s, Index phase_index, Index inlet) {
    const auto& phase = s.phases[phase_index];
    double rate = 0;
    for (const auto edge : s.nodes[inlet].outgoing) {
        rate += phase.flow[edge];
    }
    const double start = phase_index == 0 ? 0 : s.phases[phase_index - 1].end;
    return rate * (phase.end - start);
}

// Mass injected by deterministic supplies over the whole rehearsal. Bounded
// measurements leave their source concentration at zero, so they add nothing.
double deterministic_mass(const Scenario& s) {
    double total = 0;
    for (Index p = 0; p < s.phases.size(); ++p) {
        for (Index i = 0; i < s.nodes.size(); ++i) {
            if (s.nodes[i].role == Role::inlet && s.phases[p].source[i] != 0) {
                total += s.phases[p].source[i] * phase_water(s, p, i);
            }
        }
    }
    return total;
}

struct Extreme {
    double value;
    std::vector<double> point;
};

// Exact extreme of w·m over the committed polytope
//   lo <= m <= hi,  sum_lo <= sum(m) <= sum_hi
// by a greedy vertex walk: gain is bought on the most valuable segments first,
// while the mandatory minimum total is placed where it costs the least.
Extreme extremize(const std::vector<double>& w, const std::vector<double>& lo,
                  const std::vector<double>& hi, double sum_lo, double sum_hi, bool maximize) {
    const Index n = w.size();
    std::vector<Index> order(n);
    std::iota(order.begin(), order.end(), Index{0});
    std::stable_sort(order.begin(), order.end(), [&](Index a, Index b) {
        return maximize ? w[a] > w[b] : w[a] < w[b];
    });
    Extreme result{0, lo};
    double sum = std::accumulate(lo.begin(), lo.end(), 0.0);
    for (const Index i : order) {
        const bool helps = maximize ? w[i] > 0 : w[i] < 0;
        const double target = helps ? sum_hi : sum_lo;
        const double take = std::min(hi[i] - lo[i], std::max(0.0, target - sum));
        result.point[i] += take;
        sum += take;
    }
    const double scale = std::max(1.0, std::accumulate(hi.begin(), hi.end(), 0.0));
    if (sum < sum_lo - feasibility_tol * scale || sum > sum_hi + feasibility_tol * scale) {
        throw std::logic_error("committed polytope has no feasible vertex");
    }
    for (Index i = 0; i < n; ++i) {
        result.value += w[i] * result.point[i];
    }
    return result;
}

} // namespace

ReceiptRanges receipt_ranges(const Scenario& scenario) {
    if (!scenario.committed()) {
        throw std::logic_error("receipt ranges require a shared mass commitment");
    }
    std::vector<Index> outlets;
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (scenario.nodes[i].role == Role::outlet) {
            outlets.push_back(i);
        }
    }
    auto measurements = scenario.measurements;
    std::sort(measurements.begin(), measurements.end(), [](const Measurement& a, const Measurement& b) {
        return a.phase != b.phase ? a.phase < b.phase : a.inlet < b.inlet;
    });
    std::vector<SegmentWork> segments;
    segments.reserve(measurements.size());
    for (const auto& m : measurements) {
        const double water = phase_water(scenario, m.phase, m.inlet);
        segments.push_back({m.phase, m.inlet, scenario.phases[m.phase].end,
                            m.low * water, m.high * water, water,
                            std::vector<double>(outlets.size(), 0), 0});
    }
    const double deterministic = deterministic_mass(scenario);
    const double total_lo = scenario.commitment_low - deterministic;
    const double total_hi = scenario.commitment_high - deterministic;
    std::vector<double> lower;
    std::vector<double> upper;
    lower.reserve(segments.size());
    upper.reserve(segments.size());
    for (const auto& seg : segments) {
        lower.push_back(seg.low);
        upper.push_back(seg.high);
    }
    const double sum_lower = std::accumulate(lower.begin(), lower.end(), 0.0);
    const double sum_upper = std::accumulate(upper.begin(), upper.end(), 0.0);
    const double feasibility_scale =
        std::max({1.0, std::abs(total_lo), std::abs(total_hi), sum_lower, sum_upper});
    if (sum_lower > total_hi + feasibility_tol * feasibility_scale ||
        sum_upper < total_lo - feasibility_tol * feasibility_scale) {
        throw ConfigError("bounded inlet measurements contradict the shared mass commitment");
    }
    const double fill_lo = std::max(total_lo, sum_lower);
    const double fill_hi = std::min(total_hi, sum_upper);

    // Deterministic skeleton: fixed supplies and the initial field, with the
    // bounded segments contributing nothing.
    Scenario skeleton = scenario;
    skeleton.commitment_low = skeleton.commitment_high = -1;
    skeleton.measurements.clear();
    const auto base = rehearse(skeleton);
    if (std::abs(base.balance.supplied - deterministic) >
        1e-9 * std::max(1.0, std::abs(deterministic))) {
        throw std::runtime_error("deterministic supply accounting disagrees with the rehearsal");
    }
    std::vector<double> beta(outlets.size(), 0);
    for (Index o = 0; o < outlets.size(); ++o) {
        beta[o] = base.totals[outlets[o]].received;
    }
    const double beta_stored = base.balance.stored;

    // Unit response per segment: the transport operator is conservative and
    // positively homogeneous in the supply concentrations, so one rehearsal at
    // unit concentration gives the received and stored fractions per unit of
    // injected segment mass.
    Scenario blank = skeleton;
    blank.initial.clear();
    for (auto& phase : blank.phases) {
        std::fill(phase.source.begin(), phase.source.end(), 0.0);
    }
    for (auto& seg : segments) {
        if (seg.water <= 0) {
            continue;
        }
        Scenario unit = blank;
        unit.phases[seg.phase].source[seg.inlet] = 1;
        const auto response = rehearse(unit);
        double parts = 0;
        for (Index o = 0; o < outlets.size(); ++o) {
            seg.to_outlet[o] = response.totals[outlets[o]].received / seg.water;
            parts += seg.to_outlet[o];
        }
        seg.stored = response.balance.stored / seg.water;
        parts += seg.stored;
        if (std::abs(parts - 1) > 1e-7) {
            throw std::runtime_error("unit response does not conserve the injected mass");
        }
    }

    const auto received_sum = [&](const std::vector<double>& m) {
        double total = std::accumulate(beta.begin(), beta.end(), 0.0);
        for (Index i = 0; i < segments.size(); ++i) {
            double per = 0;
            for (const double a : segments[i].to_outlet) {
                per += a;
            }
            total += per * m[i];
        }
        return total;
    };
    const auto residual_of = [&](const std::vector<double>& m) {
        double total = beta_stored;
        for (Index i = 0; i < segments.size(); ++i) {
            total += segments[i].stored * m[i];
        }
        return total;
    };
    const auto make_witness = [&](const std::vector<double>& m) {
        Witness w;
        w.masses = m;
        w.total = deterministic + std::accumulate(m.begin(), m.end(), 0.0);
        w.received = received_sum(m);
        w.residual = residual_of(m);
        return w;
    };
    const auto outlet_value = [&](Index outlet, const std::vector<double>& m) {
        double value = beta[outlet];
        for (Index i = 0; i < segments.size(); ++i) {
            value += segments[i].to_outlet[outlet] * m[i];
        }
        return value;
    };

    ReceiptRanges out;
    out.commitment_low = scenario.commitment_low;
    out.commitment_high = scenario.commitment_high;
    out.deterministic = deterministic;
    out.initial = base.balance.initial;
    for (Index i = 0; i < segments.size(); ++i) {
        SegmentWindow window;
        window.phase = segments[i].phase;
        window.inlet = segments[i].inlet;
        window.end = segments[i].end;
        window.low = segments[i].low;
        window.high = segments[i].high;
        const double others_hi = sum_upper - segments[i].high;
        const double others_lo = sum_lower - segments[i].low;
        double plo = std::max(segments[i].low, total_lo - others_hi);
        double phi = std::min(segments[i].high, total_hi - others_lo);
        if (phi < plo) {
            if (plo - phi > feasibility_tol * feasibility_scale) {
                throw std::logic_error("segment projection is empty on a feasible commitment");
            }
            phi = plo;
        }
        window.feasible_low = plo;
        window.feasible_high = phi;
        window.determined =
            (phi - plo) <= 1e-9 * std::max({1.0, std::abs(plo), std::abs(phi)});
        window.to_outlet = segments[i].to_outlet;
        window.stored = segments[i].stored;
        out.segments.push_back(std::move(window));
    }
    for (Index o = 0; o < outlets.size(); ++o) {
        std::vector<double> w(segments.size(), 0);
        for (Index i = 0; i < segments.size(); ++i) {
            w[i] = segments[i].to_outlet[o];
        }
        const auto mn = extremize(w, lower, upper, fill_lo, fill_hi, false);
        const auto mx = extremize(w, lower, upper, fill_lo, fill_hi, true);
        OutletRange range;
        range.node = outlets[o];
        range.low = beta[o] + mn.value;
        range.high = beta[o] + mx.value;
        range.low_witness = make_witness(mn.point);
        range.high_witness = make_witness(mx.point);
        out.outlets.push_back(std::move(range));
    }
    {
        std::vector<double> w(segments.size(), 0);
        for (Index i = 0; i < segments.size(); ++i) {
            for (const double a : segments[i].to_outlet) {
                w[i] += a;
            }
        }
        const auto mn = extremize(w, lower, upper, fill_lo, fill_hi, false);
        const auto mx = extremize(w, lower, upper, fill_lo, fill_hi, true);
        const double base_sum = std::accumulate(beta.begin(), beta.end(), 0.0);
        out.sum_low = base_sum + mn.value;
        out.sum_high = base_sum + mx.value;
        out.sum_low_witness = make_witness(mn.point);
        out.sum_high_witness = make_witness(mx.point);
    }
    {
        std::vector<double> w(segments.size(), 0);
        for (Index i = 0; i < segments.size(); ++i) {
            w[i] = segments[i].stored;
        }
        const auto mn = extremize(w, lower, upper, fill_lo, fill_hi, false);
        const auto mx = extremize(w, lower, upper, fill_lo, fill_hi, true);
        out.residual_low = beta_stored + mn.value;
        out.residual_high = beta_stored + mx.value;
        out.residual_low_witness = make_witness(mn.point);
        out.residual_high_witness = make_witness(mx.point);
    }
    out.joint_upper = out.outlets.size() <= 1;
    if (!out.joint_upper) {
        double top = 1;
        for (const auto& range : out.outlets) {
            top = std::max(top, std::abs(range.high));
        }
        const double tol = 1e-9 * top;
        for (const auto& candidate : out.outlets) {
            bool covers = true;
            for (Index o = 0; o < out.outlets.size(); ++o) {
                if (outlet_value(o, candidate.high_witness.masses) < out.outlets[o].high - tol) {
                    covers = false;
                    break;
                }
            }
            if (covers) {
                out.joint_upper = true;
                break;
            }
        }
    }
    return out;
}

void write_receipts(std::ostream& output, const Scenario& scenario, const ReceiptRanges& ranges) {
    output.imbue(std::locale::classic());
    output << std::setprecision(15);
    output << "drainage-receipts,1\n";
    output << "COMMITMENT,low,high,deterministic_supply,initial_inventory\n";
    output << "commitment," << ranges.commitment_low << ',' << ranges.commitment_high << ','
        << ranges.deterministic << ',' << ranges.initial << '\n';
    output << "SEGMENTS,phase_end,inlet,low,high,feasible_low,feasible_high,status\n";
    for (const auto& segment : ranges.segments) {
        output << "segment," << segment.end << ',' << scenario.nodes[segment.inlet].id << ','
            << segment.low << ',' << segment.high << ',' << segment.feasible_low << ','
            << segment.feasible_high << ',' << (segment.determined ? "determined" : "free") << '\n';
    }
    output << "OUTLETS,id,low,high\n";
    for (const auto& range : ranges.outlets) {
        output << "outlet," << scenario.nodes[range.node].id << ',' << range.low << ','
            << range.high << '\n';
    }
    output << "SUM,scope,low,high\n";
    output << "sum,outlets," << ranges.sum_low << ',' << ranges.sum_high << '\n';
    output << "RESIDUAL,low,high\n";
    output << "residual," << ranges.residual_low << ',' << ranges.residual_high << '\n';
    output << "JOINT,bound,status\n";
    output << "joint,upper," << (ranges.joint_upper ? "realizable" : "separate") << '\n';
    output << "WITNESSES,target,bound,total_injected,received_sum,residual,segment_masses\n";
    const auto witness_row = [&](const std::string& target, const char* bound, const Witness& w) {
        output << "witness," << target << ',' << bound << ',' << w.total << ',' << w.received
            << ',' << w.residual;
        for (const double mass : w.masses) {
            output << ',' << mass;
        }
        output << '\n';
    };
    for (const auto& range : ranges.outlets) {
        const auto& id = scenario.nodes[range.node].id;
        witness_row(id, "lower", range.low_witness);
        witness_row(id, "upper", range.high_witness);
    }
    witness_row("sum", "lower", ranges.sum_low_witness);
    witness_row("sum", "upper", ranges.sum_high_witness);
    witness_row("residual", "lower", ranges.residual_low_witness);
    witness_row("residual", "upper", ranges.residual_high_witness);
}

} // namespace drain
