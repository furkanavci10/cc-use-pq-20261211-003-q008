#pragma once
#include "drain/model.hpp"

#include <array>
#include <cstdint>
#include <iosfwd>
#include <vector>

namespace drain {

using Field = std::vector<double>;

struct Rates {
    Field inlet;
    Field outlet;
    explicit Rates(Index nodes);
    void reset();
};

struct Exchange {
    Field inlet;
    Field outlet;
    explicit Exchange(Index nodes);
    void combine(double dt, const std::array<Rates, 3>& rates);
};

class Operator {
public:
    explicit Operator(const Scenario& scenario);
    double step_limit(const Phase& phase) const;
    void evaluate(const Field& state, const Phase& phase, Field& derivative, Rates& rates);
private:
    const Scenario& scenario_;
    Field node_mass_;
    Field node_water_;
    Field outgoing_face_;
    Field faces_;
};

class Integrator {
public:
    explicit Integrator(const Scenario& scenario);
    double step_limit(const Phase& phase) const;
    const Exchange& step(Field& state, const Phase& phase, double dt);
private:
    Operator op_;
    Field a_;
    Field b_;
    Field rhs_;
    std::array<Rates, 3> rates_;
    Exchange exchange_;
};

struct NodeTotal {
    double supplied{};
    double received{};
};

struct Closure {
    double initial{};
    double supplied{};
    double received{};
    double stored{};
    double error{};
};

class Account {
public:
    Account(const Scenario& scenario, const Field& first);
    void advance(const Exchange& exchange);
    Closure close(const Field& last) const;
    const std::vector<NodeTotal>& nodes() const { return nodes_; }
    std::vector<double> reach_inventory(const Field& state) const;
private:
    const Scenario& scenario_;
    std::vector<NodeTotal> nodes_;
    double initial_;
};

struct Reading {
    double time{};
    double value{};
};

struct SiteSeries {
    std::vector<Reading> readings;
    double maximum{};
    double maximum_time{};
    double arrival{-1};
    double exposure{};
};

class Observer {
public:
    explicit Observer(const Scenario& scenario);
    void capture(double time, const Field& state);
    std::vector<SiteSeries> take_series();
private:
    const Scenario& scenario_;
    std::vector<SiteSeries> series_;
};

struct PhaseResult {
    double end;
    Index steps;
    Closure balance;
    std::vector<NodeTotal> totals;
};

struct Result {
    Index steps{};
    Index cells{};
    double time{};
    Closure balance;
    std::vector<NodeTotal> totals;
    std::vector<SiteSeries> series;
    std::vector<PhaseResult> phases;
    std::vector<double> inventory;
    Field final_state;
};

Result rehearse(const Scenario& scenario);
void write_report(std::ostream& output, const Scenario& scenario, const Result& result);

} // namespace drain
