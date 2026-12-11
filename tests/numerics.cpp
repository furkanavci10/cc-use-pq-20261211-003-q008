#include "testkit.hpp"

#include <algorithm>
#include <numeric>

namespace {

drain::Scenario single(drain::Index cells, double flow, double diffusion, double end, bool loop) {
    drain::Scenario s;
    s.nodes = loop ? std::vector<drain::Node>{{"recirc", drain::Role::junction, {}, {}}}
         : std::vector<drain::Node>{{"up", drain::Role::inlet, {}, {}},
                                     {"down", drain::Role::outlet, {}, {}}};
    s.reaches.push_back({"reach", 0, loop ? 0u : 1u, cells, 1, 1, diffusion, 0});
    s.phases.push_back({end, {flow}, std::vector<double>(s.nodes.size())});
    s.sample_period = end;
    s.cfl = 0.4;
    s.max_steps = 500000;
    drain::seal_network(s);
    return s;
}

double cosine_average(drain::Index i, drain::Index n, double k, double offset) {
    const auto dx = 1 / static_cast<double>(n);
    const double a = dx * static_cast<double>(i) - offset;
    return (std::sin(k * (a + dx)) - std::sin(k * a)) / (k * dx);
}

double observed_error(const drain::Field& field, double k, double displacement, double amplitude) {
    double error = 0;
    for (drain::Index i = 0; i < field.size(); ++i) {
        const double reference = 1 + amplitude * cosine_average(i, field.size(), k, displacement);
        error += std::abs(reference - field[i]);
    }
    return error / static_cast<double>(field.size());
}

void stationary_diffusion() {
    const double diffusivity = 0.075;
    const double end = 0.4;
    const double pi = std::acos(-1.0);
    const double amplitude = 0.3 * std::exp(-diffusivity * pi * pi * end);
    double oldest_error = 1;
    for (const auto cells : {20u, 40u, 80u}) {
        auto s = single(cells, 0, diffusivity, end, false);
        s.initial.push_back({0, drain::Shape::cosine, 1, 0.3, 1});
        const auto result = drain::rehearse(s);
        const double e = observed_error(result.final_state, pi, 0, amplitude);
        std::cout << "zero-flux diffusion n=" << cells << " L1=" << e << '\n';
        check::truth(e < 0.0003, "absolute error bounded against heat semigroup");
        if (cells != 20) {
            check::truth(oldest_error / e > 3.9, "Neumann diffusion converges quadratically");
        }
        oldest_error = e;
        check::close(result.balance.initial, 1, 1e-14, "initial cosine average");
        check::close(result.balance.stored, 1, 4e-13, "closed diffusion stores all mass");
        check::close(result.balance.received, 0, 0, "stationary boundary receives no mass");
        check::close(result.balance.supplied, 0, 0, "stationary boundary supplies no mass");
    }
}

void periodic_transport() {
    const double end = 0.31;
    const double k = 2 * std::acos(-1.0);
    double previous = 0;
    for (const auto cells : {48u, 96u, 192u}) {
        auto s = single(cells, 0.7, 0.0004, end, true);
        s.initial.push_back({0, drain::Shape::cosine, 1, 0.2, 1});
        const auto result = drain::rehearse(s);
        const double e = observed_error(result.final_state, k, 0.7 * end,
                                         0.2 * std::exp(-0.0004 * k * k * end));
        std::cout << "recirculation n=" << cells << " L1=" << e << '\n';
        check::truth(e < 0.0015, "absolute periodic transport reference");
        if (previous > 0) {
            check::truth(previous / e > 3.0, "smooth periodic transport exceeds first order");
        }
        previous = e;
        check::close(result.balance.stored, 1, 4e-13, "periodic mass stays in control volume");
        check::close(result.balance.supplied + result.balance.received, 0, 0, "no external exchange in loop");
    }
}

void temporal_refinement() {
    constexpr double diffusion = 0.05;
    constexpr drain::Index cells = 18;
    const double dx = 1.0 / cells;
    const double pi = std::acos(-1.0);
    const double theta = 4 * pi * dx;
    const double eigenvalue = 2 * diffusion * (std::cos(theta) - 1) / (dx * dx);
    const double end = 0.15;
    auto s = single(cells, 0, diffusion, end, false);
    s.initial.push_back({0, drain::Shape::cosine, 1, 0.2, 4});
    auto seed = drain::initial_field(s);
    double previous = 0;
    for (const unsigned steps : {8u, 16u, 32u}) {
        auto field = seed;
        drain::Integrator integral(s);
        for (unsigned i = 0; i < steps; ++i) {
            integral.step(field, s.phases.front(), end / steps);
        }
        double norm = 0;
        for (drain::Index cell = 0; cell < cells; ++cell) {
            const auto exact = 1 + (seed[cell] - 1) * std::exp(eigenvalue * end);
            norm = std::max(norm, std::abs(field[cell] - exact));
        }
        std::cout << "RK time steps=" << steps << " Linf=" << norm << '\n';
        check::truth(norm < 2e-5, "temporal error against exact finite-volume eigenmode");
        if (previous != 0) {
            check::truth(previous / norm > 7.5, "third-order time refinement");
        }
        previous = norm;
    }
}

void constant_open_boundary() {
    auto s = single(112, 0.3, 0.02, 0.6, false);
    s.initial.push_back({0, drain::Shape::uniform, 2, 0, 0});
    s.phases.front().source[0] = 2;
    const auto result = drain::rehearse(s);
    check::close(result.balance.supplied, 0.36, 4e-14, "known integrated inlet flux");
    check::close(result.balance.received, 0.36, 4e-14, "known integrated outlet flux");
    for (const double cell : result.final_state) {
        check::close(cell, 2, 6e-15, "constant preserved through nonzero boundary exchange");
    }
    check::close(result.balance.error, 0, 1e-13, "open-domain mass closes");
}

void bounded_front() {
    auto s = single(120, 1, 0.0001, 0.22, false);
    s.initial.push_back({0, drain::Shape::patch, 1, 0.17, 0.42});
    auto result = drain::rehearse(s);
    check::truth(*std::min_element(result.final_state.begin(), result.final_state.end()) >= -1e-13,
                 "no nonphysical negative concentrations");
    check::truth(*std::max_element(result.final_state.begin(), result.final_state.end()) < 1.001,
                 "bounded plateaus in this open-front control");
    check::close(result.balance.initial, 0.25, 2e-13, "initial patch mass");
    check::close(result.balance.error, 0, 2e-13, "advancing the narrow front conserves mass");
    double center = 0;
    double mass = 0;
    for (drain::Index i = 0; i < result.final_state.size(); ++i) {
        const double location = (static_cast<double>(i) + 0.5) / result.final_state.size();
        center += result.final_state[i] * location;
        mass += result.final_state[i];
    }
    check::close(center / mass, 0.515, 0.001, "transported center tracks known characteristic");
}

} // namespace

int main() {
    return check::main_of([] {
        stationary_diffusion();
        periodic_transport();
        temporal_refinement();
        constant_open_boundary();
        bounded_front();
    });
}
