#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>

namespace drain {

Exchange::Exchange(Index nodes) : inlet(nodes), outlet(nodes) {}

void Exchange::combine(double dt, const std::array<Rates, 3>& rates) {
    for (Index i = 0; i < inlet.size(); ++i) {
        inlet[i] = (dt / 6) * (rates[0].inlet[i] + rates[1].inlet[i] + 4 * rates[2].inlet[i]);
        outlet[i] = (dt / 6) * (rates[0].outlet[i] + rates[1].outlet[i] + 4 * rates[2].outlet[i]);
    }
}

Integrator::Integrator(const Scenario& s) : op_(s), a_(s.cells), b_(s.cells), rhs_(s.cells),
    rates_{Rates(s.nodes.size()), Rates(s.nodes.size()), Rates(s.nodes.size())}, exchange_(s.nodes.size()) {}

double Integrator::step_limit(const Phase& phase) const {
    return op_.step_limit(phase);
}

const Exchange& Integrator::step(Field& state, const Phase& phase, double dt) {
    if (!std::isfinite(dt) || !(dt > 0)) {
        throw std::runtime_error("invalid positive time step");
    }
    op_.evaluate(state, phase, rhs_, rates_[0]);
    for (Index i = 0; i < state.size(); ++i) {
        a_[i] = state[i] + dt * rhs_[i];
    }
    op_.evaluate(a_, phase, rhs_, rates_[1]);
    for (Index i = 0; i < state.size(); ++i) {
        b_[i] = 0.75 * state[i] + 0.25 * (a_[i] + dt * rhs_[i]);
    }
    op_.evaluate(b_, phase, rhs_, rates_[2]);
    for (Index i = 0; i < state.size(); ++i) {
        state[i] = (state[i] + 2 * (b_[i] + dt * rhs_[i])) / 3;
        if (!std::isfinite(state[i]) || state[i] < -1e-10) {
            throw std::runtime_error("unstable concentration; shorten the time step");
        }
    }
    exchange_.combine(dt, rates_);
    return exchange_;
}

} // namespace drain
