#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace drain {
namespace {

double limited(double left, double center, double right) {
    const double a = center - left;
    const double b = right - center;
    if (a * b <= 0) {
        return 0;
    }
    const double s = std::min({2 * std::abs(a), 2 * std::abs(b), std::abs(a + b) / 2});
    return std::copysign(s, a);
}

double bounded_face(double left, double cell, double right) {
    return cell + 0.5 * limited(left, cell, right);
}

double tail_value(const Reach& reach, const Field& state) {
    const Index index = reach.offset + reach.cells - 1;
    const double tail = state[index];
    // An open downstream boundary uses an outflow extrapolation.
    const double extension = reach.from == reach.to ? state[reach.offset]
        : 2 * tail - state[index - 1];
    return std::clamp(bounded_face(state[index - 1], tail, extension), 0.0, 2 * std::max(0.0, tail));
}

} // namespace

Rates::Rates(Index nodes) : inlet(nodes), outlet(nodes) {}

void Rates::reset() {
    std::fill(inlet.begin(), inlet.end(), 0);
    std::fill(outlet.begin(), outlet.end(), 0);
}

Operator::Operator(const Scenario& s) : scenario_(s), node_mass_(s.nodes.size()),
    node_water_(s.nodes.size()), outgoing_face_(s.reaches.size()) {
    Index widest = 0;
    for (const auto& edge : scenario_.reaches) {
        widest = std::max(widest, edge.cells);
    }
    faces_.resize(widest + 1);
}

double Operator::step_limit(const Phase& phase) const {
    double limit = std::numeric_limits<double>::infinity();
    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const double dx = reach.width();
        const double adv = phase.flow[r] / reach.volume();
        const double diff = 2 * reach.dispersion / (dx * dx);
        if (adv + diff > 0) {
            limit = std::min(limit, scenario_.cfl / (adv + diff));
        }
    }
    return limit;
}

void Operator::evaluate(const Field& state, const Phase& phase, Field& derivative, Rates& rates) {
    if (state.size() != scenario_.cells || derivative.size() != state.size()) {
        throw std::logic_error("transport state dimensions disagree");
    }
    rates.reset();
    std::fill(node_mass_.begin(), node_mass_.end(), 0);
    std::fill(node_water_.begin(), node_water_.end(), 0);
    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const double q = phase.flow[r];
        const double flux = q * tail_value(reach, state);
        outgoing_face_[r] = flux;
        node_mass_[reach.to] += flux;
        node_water_[reach.from] += q;
    }

    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const auto& upstream = scenario_.nodes[reach.from];
        const auto& downstream = scenario_.nodes[reach.to];
        const double q = phase.flow[r];
        const double div = reach.area * reach.dispersion / reach.width();
        const Index start = reach.offset;
        const Index last = start + reach.cells - 1;
        const bool loop = reach.from == reach.to;

        const double start_concentration = upstream.role == Role::inlet ? phase.source[reach.from]
            : node_water_[reach.from] > 0 ? node_mass_[reach.from] / node_water_[reach.from] : 0;
        faces_[0] = q * start_concentration;
        if (loop) {
            faces_[0] = outgoing_face_[r] - div * (state[start] - state[last]);
        }
        if (upstream.role == Role::inlet) {
            rates.inlet[reach.from] += faces_[0];
        }

        const double ghost = loop ? state[last] : start_concentration;
        for (Index f = 1; f < reach.cells; ++f) {
            const Index upstream_cell = start + f - 1;
            const double left = f == 1 ? ghost : state[upstream_cell - 1];
            const double center = state[upstream_cell];
            const double right = state[upstream_cell + 1];
            faces_[f] = q * bounded_face(left, center, right) - div * (right - center);
        }
        faces_[reach.cells] = loop ? faces_[0] : outgoing_face_[r];
        if (downstream.role == Role::outlet) {
            rates.outlet[reach.to] += faces_[reach.cells];
        }
        const double inverse_volume = 1 / reach.volume();
        for (Index i = 0; i < reach.cells; ++i) {
            derivative[start + i] = (faces_[i] - faces_[i + 1]) * inverse_volume;
        }
    }
}

} // namespace drain
