#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace drain {
namespace {

double read_site(const Reach& r, double position, const Field& field) {
    const double cell_index = position / r.width() - 0.5;
    if (cell_index <= 0) {
        return field[r.offset];
    }
    if (cell_index >= static_cast<double>(r.cells - 1)) {
        return field[r.offset + r.cells - 1];
    }
    const auto lower = static_cast<Index>(std::floor(cell_index));
    const double weight = cell_index - static_cast<double>(lower);
    return (1 - weight) * field[r.offset + lower] + weight * field[r.offset + lower + 1];
}

double threshold_time(const Reading& before, const Reading& after, double threshold) {
    if (before.value >= threshold) {
        return before.time;
    }
    if (after.value < threshold) {
        return -1;
    }
    const double factor = (threshold - before.value) / (after.value - before.value);
    return before.time + factor * (after.time - before.time);
}

void include(SiteSeries& site, Reading next, double threshold) {
    const bool empty = site.readings.empty();
    if (empty || site.maximum < next.value) {
        site.maximum = next.value;
        site.maximum_time = next.time;
    }

    if (empty) {
        if (next.value >= threshold) {
            site.arrival = next.time;
        }
    } else {
        const auto& previous = site.readings.back();
        if (next.time <= previous.time) {
            throw std::logic_error("site clock is not increasing");
        }
        const double dt = next.time - previous.time;
        site.exposure += dt * (previous.value + next.value) / 2;
        if (site.arrival < 0) {
            site.arrival = threshold_time(previous, next, threshold);
        }
    }
    site.readings.push_back(next);
}

} // namespace

Observer::Observer(const Scenario& s) : scenario_(s), series_(s.sites.size()) {
    if (s.phases.empty()) {
        throw std::logic_error("cannot observe a rehearsal with no stages");
    }
}

void Observer::capture(double time, const Field& state) {
    if (!std::isfinite(time) || time < 0 || state.size() != scenario_.cells) {
        throw std::logic_error("invalid site observation");
    }
    for (Index i = 0; i < scenario_.sites.size(); ++i) {
        const auto& site = scenario_.sites[i];
        const double measured = read_site(scenario_.reaches[site.reach], site.position, state);
        if (!std::isfinite(measured)) {
            throw std::runtime_error("could not observe site " + site.id);
        }
        include(series_[i], {time, measured}, site.threshold);
    }
}

std::vector<SiteSeries> Observer::take_series() {
    return std::move(series_);
}

} // namespace drain
