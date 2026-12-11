#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <ostream>

namespace drain {
namespace {

void write_balance(std::ostream& stream, const Closure& balance) {
    stream << balance.initial << ',' << balance.supplied << ',' << balance.received << ','
        << balance.stored << ',' << balance.error;
}

void write_sites(std::ostream& stream, const Scenario& scenario, const Result& result) {
    stream << "SITES,id,reach,position,threshold,peak,peak_time,arrival,exposure,count\n";
    for (Index i = 0; i < scenario.sites.size(); ++i) {
        const auto& site = scenario.sites[i];
        const auto& series = result.series[i];
        stream << "site," << site.id << ',' << scenario.reaches[site.reach].id << ','
            << site.position << ',' << site.threshold << ',' << series.maximum << ','
            << series.maximum_time << ',';
        if (series.arrival < 0) {
            stream << "unobserved";
        } else {
            stream << series.arrival;
        }
        stream << ',' << series.exposure << ',' << series.readings.size() << '\n';
    }
}

void write_nodes(std::ostream& stream, const Scenario& scenario, const Result& result) {
    stream << "NODES,id,role,supplied,received";
    stream << '\n';
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        const auto& node = scenario.nodes[i];
        const auto& totals = result.totals[i];
        stream << "node," << node.id << ',' << role_name(node.role) << ','
            << totals.supplied << ',' << totals.received << '\n';
    }
}

void write_receipts(std::ostream& stream, const Scenario& scenario, const Result& result) {
    stream << "RECEIPTS,node,start,end,supplied,received\n";
    double start = 0;
    for (Index i = 0; i < result.phases.size(); ++i) {
        for (Index n = 0; n < scenario.nodes.size(); ++n) {
            const auto& node = scenario.nodes[n];
            if (node.role == Role::junction) {
                continue;
            }
            const NodeTotal old = i == 0 ? NodeTotal{} : result.phases[i - 1].totals[n];
            const auto next = result.phases[i].totals[n];
            stream << "receipt," << node.id << ',' << start << ',' << result.phases[i].end
                << ',' << next.supplied - old.supplied << ',' << next.received - old.received << '\n';
        }
        start = result.phases[i].end;
    }
}

void write_reaches(std::ostream& stream, const Scenario& scenario, const Result& result) {
    stream << "INVENTORY,reach,cells,stored,minimum,maximum\n";
    for (Index i = 0; i < scenario.reaches.size(); ++i) {
        const auto& reach = scenario.reaches[i];
        const auto first = result.final_state.begin() + static_cast<Field::difference_type>(reach.offset);
        const auto end = first + static_cast<Field::difference_type>(reach.cells);
        const auto extrema = std::minmax_element(first, end);
        stream << "reach," << reach.id << ',' << reach.cells << ',' << result.inventory[i]
            << ',' << *extrema.first << ',' << *extrema.second << '\n';
    }
}

} // namespace

void write_report(std::ostream& output, const Scenario& scenario, const Result& result) {
    output.imbue(std::locale::classic());
    output << std::setprecision(15);
    output << "drainage-report,1\n";
    output << "RUN,end,steps,cells\nrun," << result.time << ',' << result.steps << ','
        << result.cells << '\n';
    output << "BALANCE,initial,supplied,received,stored,error\nbalance,";
    write_balance(output, result.balance);
    output << '\n';
    output << "PHASES,end,steps,initial,supplied,received,stored,error\n";
    for (const auto& stage : result.phases) {
        output << "phase," << stage.end << ',' << stage.steps << ',';
        write_balance(output, stage.balance);
        output << '\n';
    }
    write_nodes(output, scenario, result);
    write_receipts(output, scenario, result);
    write_reaches(output, scenario, result);
    write_sites(output, scenario, result);
    output << "SAMPLES,site,time,concentration\n";
    for (Index i = 0; i < scenario.sites.size(); ++i) {
        for (const auto& reading : result.series[i].readings) {
            output << "sample," << scenario.sites[i].id << ',' << reading.time << ',' << reading.value << '\n';
        }
    }
}

} // namespace drain
