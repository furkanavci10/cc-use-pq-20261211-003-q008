#include "drain/commission.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <ostream>
#include <utility>

namespace drain {
namespace {

bool identity(const Scenario& a, const Scenario& b) {
    if (a.nodes.size() != b.nodes.size() || a.reaches.size() != b.reaches.size() ||
        a.sites.size() != b.sites.size()) {
        return false;
    }
    for (Index i = 0; i < a.nodes.size(); ++i) {
        const auto& left = a.nodes[i];
        const auto& right = b.nodes[i];
        if (left.id != right.id || left.role != right.role) {
            return false;
        }
    }
    for (Index i = 0; i < a.reaches.size(); ++i) {
        const auto& left = a.reaches[i];
        const auto& right = b.reaches[i];
        if (left.id != right.id || left.from != right.from || left.to != right.to ||
            left.length != right.length || left.area != right.area) {
            return false;
        }
    }
    for (Index i = 0; i < a.sites.size(); ++i) {
        const auto& left = a.sites[i];
        const auto& right = b.sites[i];
        if (left.id != right.id || left.reach != right.reach ||
            left.position != right.position || left.threshold != right.threshold) {
            return false;
        }
    }
    return true;
}

double worst_receipt_shift(Index outlet, const Result& a, const Result& b) {
    double max_shift = 0;
    for (Index i = 0; i < a.phases.size(); ++i) {
        const double old_mass = a.phases[i].totals[outlet].received;
        const double new_mass = b.phases[i].totals[outlet].received;
        max_shift = std::max(max_shift, std::abs(new_mass - old_mass));
    }
    return max_shift;
}

void arrival(std::ostream& out, double time) {
    if (time < 0) {
        out << "unobserved";
    } else {
        out << time;
    }
}

} // namespace

void require_comparable(const Scenario& a, const Scenario& b) {
    if (a.committed() || b.committed()) {
        throw ConfigError("comparison requires deterministic scenarios without a shared mass commitment");
    }
    if (!identity(a, b)) {
        throw ConfigError("comparison requires the same ordered physical nodes, reaches and monitoring sites");
    }
    if (a.sample_period != b.sample_period || a.phases.size() != b.phases.size()) {
        throw ConfigError("comparison requires a common observation calendar");
    }
    for (Index i = 0; i < a.phases.size(); ++i) {
        if (a.phases[i].end != b.phases[i].end) {
            throw ConfigError("comparison requires identical phase boundaries");
        }
    }
}

Review compare(const Scenario& scenario, const Result& baseline, const Result& alternative) {
    if (baseline.totals.size() != scenario.nodes.size() ||
        alternative.totals.size() != scenario.nodes.size() ||
        baseline.series.size() != scenario.sites.size() ||
        alternative.series.size() != scenario.sites.size() ||
        baseline.phases.size() != scenario.phases.size() ||
        alternative.phases.size() != scenario.phases.size()) {
        throw std::logic_error("comparison result does not match the assessment scenario");
    }
    Review r{};
    r.baseline_closure = baseline.balance.error;
    r.alternative_closure = alternative.balance.error;
    r.delivered_shift = alternative.balance.received - baseline.balance.received;
    r.remaining_shift = alternative.balance.stored - baseline.balance.stored;
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (scenario.nodes[i].role == Role::outlet) {
            const auto left = baseline.totals[i].received;
            const auto right = alternative.totals[i].received;
            r.receipts.push_back({i, left, right, right - left,
                                 worst_receipt_shift(i, baseline, alternative)});
        }
    }
    for (Index i = 0; i < scenario.sites.size(); ++i) {
        const auto& left = baseline.series[i];
        const auto& right = alternative.series[i];
        r.stations.push_back({i, left.arrival, right.arrival,
                               right.maximum - left.maximum, right.exposure - left.exposure});
    }
    return r;
}

void write_comparison(std::ostream& out, const Scenario& scenario, const Review& r) {
    out.imbue(std::locale::classic());
    out << std::setprecision(15) << "drainage-comparison,1\n";
    out << "BALANCES,baseline_closure,alternative_closure,delivery_shift,inventory_shift\n";
    out << "balances," << r.baseline_closure << ',' << r.alternative_closure << ','
        << r.delivered_shift << ',' << r.remaining_shift << '\n';
    out << "OUTLETS,id,baseline_mass,alternative_mass,delta,worst_phase_boundary_delta\n";
    for (const auto& receipt : r.receipts) {
        out << "outlet," << scenario.nodes[receipt.node].id << ',' << receipt.baseline
            << ',' << receipt.alternative << ',' << receipt.difference << ',' << receipt.moved_so_far << '\n';
    }
    out << "SITES,id,baseline_arrival,alternative_arrival,peak_change,exposure_change\n";
    for (const auto& station : r.stations) {
        out << "site," << scenario.sites[station.site].id << ',';
        arrival(out, station.baseline_arrival);
        out << ',';
        arrival(out, station.alternative_arrival);
        out << ',' << station.peak_shift << ',' << station.exposure_shift << '\n';
    }
}

} // namespace drain
