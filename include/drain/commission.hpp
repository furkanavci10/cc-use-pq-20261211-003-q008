#pragma once
#include "drain/engine.hpp"

#include <iosfwd>
#include <vector>

namespace drain {

struct PathTiming {
    Index outlet;
    double seconds;
    Index sources;
};

struct HydraulicForecast {
    double start;
    double end;
    double water_in;
    double water_out;
    double stable_step;
    Index minimum_steps;
    std::vector<Index> stagnant;
    std::vector<PathTiming> outlet_times;
};

struct OutletComparison {
    Index node;
    double baseline;
    double alternative;
    double difference;
    double moved_so_far;
};

struct SiteComparison {
    Index site;
    double baseline_arrival;
    double alternative_arrival;
    double peak_shift;
    double exposure_shift;
};

struct Review {
    double baseline_closure;
    double alternative_closure;
    double delivered_shift;
    double remaining_shift;
    std::vector<OutletComparison> receipts;
    std::vector<SiteComparison> stations;
};

std::vector<HydraulicForecast> forecast(const Scenario&);
void write_forecast(std::ostream&, const Scenario&, const std::vector<HydraulicForecast>&);
void require_comparable(const Scenario&, const Scenario&);
Review compare(const Scenario&, const Result&, const Result&);
void write_comparison(std::ostream&, const Scenario&, const Review&);

} // namespace drain
