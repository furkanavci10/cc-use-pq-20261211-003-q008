#include "drain/model.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace drain {
namespace {

bool valid(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

void need(bool condition, const std::string& why) {
    if (!condition) {
        throw ConfigError(why);
    }
}

void validate_controls(const Scenario& s) {
    need(!s.nodes.empty() && s.nodes.size() <= 128, "scenario requires 1 to 128 nodes");
    need(!s.reaches.empty() && s.reaches.size() <= 128, "scenario requires 1 to 128 reaches");
    need(!s.phases.empty() && s.phases.size() <= 128, "scenario requires 1 to 128 phases");
    need(s.sites.size() <= 128, "too many monitoring sites");
    need(valid(s.sample_period, 1e-6, 1e6), "sampling period is out of range");
    need(valid(s.cfl, 0.02, 0.45), "CFL must be between 0.02 and 0.45");
    need(s.max_steps > 0 && s.max_steps <= 2000000, "step limit is out of range");
}

void connect(Scenario& s) {
    std::set<std::string> node_names;
    for (auto& node : s.nodes) {
        need(!node.id.empty() && node_names.insert(node.id).second, "duplicate node id");
        node.incoming.clear();
        node.outgoing.clear();
    }
    s.cells = 0;
    std::set<std::string> reach_names;
    for (Index index = 0; index < s.reaches.size(); ++index) {
        auto& edge = s.reaches[index];
        need(!edge.id.empty() && reach_names.insert(edge.id).second, "duplicate reach id");
        need(edge.from < s.nodes.size() && edge.to < s.nodes.size(), "invalid reach endpoint");
        need(edge.cells >= 4 && edge.cells <= cell_limit - s.cells, "invalid reach cell budget");
        need(valid(edge.length, 0.01, 100000) && valid(edge.area, 0.001, 10000)
             && valid(edge.dispersion, 0, 1000), "invalid geometry for reach " + edge.id);
        if (edge.from == edge.to) {
            need(s.nodes[edge.from].role == Role::junction &&
                 s.reaches.size() == 1 && s.nodes.size() == 1,
                 "closed-loop fixture must be an isolated single-reach junction");
        }
        edge.offset = s.cells;
        s.cells += edge.cells;
        s.nodes[edge.from].outgoing.push_back(index);
        s.nodes[edge.to].incoming.push_back(index);
    }
    for (const auto& node : s.nodes) {
        need(!node.incoming.empty() || !node.outgoing.empty(), "disconnected node " + node.id);
        if (node.role == Role::inlet) {
            need(node.incoming.empty() && !node.outgoing.empty(), "invalid inlet topology " + node.id);
        } else if (node.role == Role::outlet) {
            need(!node.incoming.empty() && node.outgoing.empty(), "invalid outlet topology " + node.id);
        } else {
            need(!node.incoming.empty() && !node.outgoing.empty(), "junction needs both directions " + node.id);
        }
    }
}

double water_at(const Phase& phase, const std::vector<Index>& edges) {
    double total = 0;
    for (const auto edge : edges) {
        total += phase.flow[edge];
    }
    return total;
}

void validate_phases(const Scenario& s) {
    double previous = 0;
    for (const auto& phase : s.phases) {
        need(valid(phase.end, previous + 1e-7, 1e6), "phase end must strictly increase");
        need(phase.flow.size() == s.reaches.size() && phase.source.size() == s.nodes.size(),
             "phase vectors do not match topology");
        for (double q : phase.flow) {
            need(valid(q, 0, 1e5), "phase flow must be finite and nonnegative");
        }
        for (Index i = 0; i < s.nodes.size(); ++i) {
            const auto& node = s.nodes[i];
            if (node.role == Role::junction) {
                const auto in = water_at(phase, node.incoming);
                const auto out = water_at(phase, node.outgoing);
                need(std::abs(in - out) <= 5e-13 * std::max(in, out),
                     "unbalanced water at junction " + node.id);
            }
            const auto c = phase.source[i];
            need(valid(c, 0, 1e5) && (node.role == Role::inlet || c == 0),
                 "invalid source concentration at " + node.id);
        }
        previous = phase.end;
    }
    const double observation_points = std::ceil(previous / s.sample_period)
        + static_cast<double>(s.phases.size()) + 1;
    need(observation_points <= 2000000, "too many observation times");
    if (!s.sites.empty()) {
        need(observation_points * static_cast<double>(s.sites.size()) <= sample_row_limit,
             "sample schedule exceeds row budget");
    }
}

void validate_series(const Scenario& s) {
    std::set<std::string> site_names;
    for (const auto& site : s.sites) {
        need(!site.id.empty() && site_names.insert(site.id).second,
             "duplicate monitoring site id");
        need(site.reach < s.reaches.size(), "invalid site reach");
        need(valid(site.position, 0, s.reaches[site.reach].length)
            && valid(site.threshold, 0, 1e5), "invalid location or threshold for site " + site.id);
    }
    std::set<Index> seeded;
    for (const auto& init : s.initial) {
        need(init.reach < s.reaches.size() && seeded.insert(init.reach).second,
             "invalid or duplicate initial reach");
        const auto& reach = s.reaches[init.reach];
        if (init.shape == Shape::uniform) {
            need(valid(init.first, 0, 1e5), "invalid uniform concentration");
        } else if (init.shape == Shape::patch) {
            need(valid(init.first, 0, 1e5) && valid(init.second, 0, reach.length)
                && valid(init.third, init.second, reach.length) && init.second < init.third,
                 "invalid initial patch boundaries");
        } else if (init.shape == Shape::cosine) {
            need(valid(init.first, 0, 1e5) && valid(init.second, -init.first, init.first)
                && valid(init.third, 1, 32) && std::floor(init.third) == init.third,
                 "invalid initial cosine profile");
        } else {
            throw ConfigError("invalid initial profile");
        }
    }
}

void validate_commitment(const Scenario& s) {
    if (!s.committed()) {
        need(s.measurements.empty(), "bounded inlet measurements require a shared mass commitment");
        return;
    }
    need(valid(s.commitment_low, 0, 1e18) && valid(s.commitment_high, s.commitment_low, 1e18),
         "committed total mass must be a finite nonnegative range");
    need(!s.measurements.empty(), "shared mass commitment requires bounded inlet measurements");
    std::set<std::pair<Index, Index>> seen;
    for (const auto& m : s.measurements) {
        need(m.phase < s.phases.size() && m.inlet < s.nodes.size(),
             "bounded measurement outside the scenario");
        need(s.nodes[m.inlet].role == Role::inlet, "bounded measurement must name an inlet");
        need(valid(m.low, 0, 1e5) && valid(m.high, m.low, 1e5), "invalid measurement bounds");
        need(s.phases[m.phase].source[m.inlet] == 0,
             "bounded measurement replaces the deterministic supply");
        need(seen.emplace(m.phase, m.inlet).second, "duplicate bounded measurement");
    }
    // The measurements must leave at least one feasible total injection:
    // deterministic supplies plus every segment window, against the commitment.
    double deterministic = 0;
    double previous = 0;
    for (Index p = 0; p < s.phases.size(); ++p) {
        const double duration = s.phases[p].end - previous;
        previous = s.phases[p].end;
        for (Index i = 0; i < s.nodes.size(); ++i) {
            if (s.nodes[i].role == Role::inlet) {
                deterministic += s.phases[p].source[i] * water_at(s.phases[p], s.nodes[i].outgoing)
                    * duration;
            }
        }
    }
    double window_low = 0;
    double window_high = 0;
    for (const auto& m : s.measurements) {
        const double start = m.phase == 0 ? 0 : s.phases[m.phase - 1].end;
        const double water = water_at(s.phases[m.phase], s.nodes[m.inlet].outgoing)
            * (s.phases[m.phase].end - start);
        window_low += m.low * water;
        window_high += m.high * water;
    }
    const double lo = s.commitment_low - deterministic;
    const double hi = s.commitment_high - deterministic;
    const double scale = std::max({1.0, std::abs(lo), std::abs(hi), window_low, window_high});
    need(window_low <= hi + 1e-9 * scale && window_high >= lo - 1e-9 * scale,
         "bounded inlet measurements contradict the shared mass commitment");
}

double local_value(const Reach& e, const Initial& entry, Index i, bool periodic) {
    if (entry.shape == Shape::uniform) {
        return entry.first;
    }
    const double dx = e.width();
    const double left = static_cast<double>(i) * dx;
    const double right = left + dx;
    if (entry.shape == Shape::patch) {
        const double overlap = std::max(0.0, std::min(right, entry.third) - std::max(left, entry.second));
        return entry.first * std::min(1.0, overlap / dx);
    }
    const double pi = std::acos(-1.0);
    const double k = (periodic ? 2 : 1) * pi * entry.third / e.length;
    return entry.first + entry.second * (std::sin(k * right) - std::sin(k * left)) / (k * dx);
}

} // namespace

const char* role_name(Role r) {
    switch (r) {
        case Role::inlet: return "inlet";
        case Role::junction: return "junction";
        case Role::outlet: return "outlet";
    }
    throw ConfigError("unknown node role");
}

void seal_network(Scenario& scenario) {
    validate_controls(scenario);
    connect(scenario);
    validate_phases(scenario);
    validate_series(scenario);
    validate_commitment(scenario);
}

std::vector<double> initial_field(const Scenario& scenario) {
    std::vector<double> field(scenario.cells, 0);
    for (const auto& init : scenario.initial) {
        const auto& reach = scenario.reaches[init.reach];
        for (Index i = 0; i < reach.cells; ++i) {
            field[reach.offset + i] = local_value(reach, init, i, reach.from == reach.to);
        }
    }
    return field;
}

} // namespace drain
