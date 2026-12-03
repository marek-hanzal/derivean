#include "hydrology/fn/LakeInternal.hpp"

#include "hydrology/fn/Evaporation.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

namespace derivean::hydrology::detail {
namespace {

double exposedLoss(const planet::Planet& planet, size_t cell, std::span<const double> runoff) {
    const float temperature = planet.climate.temperature.empty() ? 15.0f : planet.climate.temperature[cell] - 273.15f;
    if (temperature <= 0.0f) return 0.0;
    // Runoff includes part of the same rain. A lake receives the balance directly.
    const double rain = runoff.empty() ? 0.0 : planet.climate.precipitation[cell];
    return (double(evaporativeDemand(temperature)) - rain) * planet.grid->area[cell]
        + (runoff.empty() ? 0.0 : runoff[cell]);
}

} // namespace

bool shallowFirst(const planet::Planet& planet, int32_t a, int32_t b) {
    return std::tie(planet.topography.elevation[a], a) < std::tie(planet.topography.elevation[b], b);
}

std::vector<Terrace> lakeTerraces(const planet::Planet& planet, const LakeBasin& lake,
                                  std::span<const double> runoff, bool settling) {
    std::vector<Terrace> terraces;
    const double lowest = planet.topography.elevation[lake.floor.front()];
    if (lowest >= lake.spill) return {{lake.spill, 0.0, 0.0, 0.0}};
    terraces.reserve(lake.floor.size());
    double area = 0.0, loss = 0.0, volume = 0.0, floor = lowest;
    for (size_t k = 0; k < lake.floor.size();) {
        const double next = planet.topography.elevation[lake.floor[k]];
        if (next >= lake.spill) break;
        volume += area * (next - floor);
        floor = next;
        do {
            const size_t cell = size_t(lake.floor[k++]);
            area += planet.grid->area[cell];
            if (!settling) loss += exposedLoss(planet, cell, runoff);
        } while (k < lake.floor.size() && planet.topography.elevation[lake.floor[k]] == floor);
        terraces.push_back({floor, volume, area, loss});
    }
    return terraces;
}

double capacityOf(const std::vector<Terrace>& terraces, double spill) {
    const auto& last = terraces.back();
    return last.volume + last.area * (spill - last.floor);
}

std::vector<Terrace>::const_iterator terraceAbove(const std::vector<Terrace>& terraces, double volume) {
    return std::upper_bound(terraces.begin(), terraces.end(), volume,
        [](double v, const Terrace& t) { return v < t.volume; });
}

double integrateLake(const std::vector<Terrace>& terraces, double inflow, double capacity,
                     double limit, double volume, double& years) {
    const auto raised = terraceAbove(terraces, volume) - 1;
    const auto lowered = volume == raised->volume && raised != terraces.begin() ? raised - 1 : raised;
    if (inflow > raised->loss) {
        for (auto top = raised; years > 0.0 && volume < limit; ++top) {
            const double rate = inflow - top->loss;
            if (rate <= 0.0) break;
            const auto next = top + 1;
            const double boundary = std::min(limit, next == terraces.end() ? capacity : next->volume);
            const double elapsed = (boundary - volume) / rate;
            if (elapsed > years) {
                const double result = std::min(boundary, volume + years * rate);
                years = 0.0;
                return result;
            }
            volume = boundary;
            years -= elapsed;
        }
    } else if (inflow < lowered->loss) {
        for (auto bottom = lowered; years > 0.0 && volume > 0.0; --bottom) {
            const double rate = bottom->loss - inflow;
            if (rate <= 0.0) break;
            const double elapsed = (volume - bottom->volume) / rate;
            if (elapsed > years) return std::max(bottom->volume, volume - years * rate);
            volume = bottom->volume;
            years -= elapsed;
            if (bottom == terraces.begin()) break;
        }
    }
    return volume;
}

double fundedVolume(double initial, double available) {
    const double sum = initial + available;
    return sum - initial > available ? std::nextafter(sum, initial) : sum;
}

LakeBalance balanceLake(const LakeBasin& lake, const std::vector<Terrace>& terraces,
                        double capacity, double dtYears, double& available, bool settling) {
    const double initial = std::min(capacity, lake.retained);
    const double limit = std::min(capacity, fundedVolume(initial, available));
    double years = dtYears;
    const double volume = settling ? initial : integrateLake(terraces, lake.inflow, capacity, limit, initial, years);
    const double before = available;
    available -= std::min(available, std::max(0.0, volume - initial));
    const double overflow = volume == capacity
        ? std::max(0.0, lake.inflow - terraces.back().loss) * years : 0.0;
    return {volume, lake.retained - initial, overflow, before - available};
}

void placeLakeWater(planet::Planet& planet, const LakeBasin& lake, const std::vector<Terrace>& terraces,
                    double capacity, double volume) {
    if (volume <= 0.0) return;
    const auto top = terraceAbove(terraces, volume) - 1;
    const double stage = volume == capacity ? lake.spill : top->floor + (volume - top->volume) / top->area;
    double remaining = volume;
    for (int32_t cell : lake.floor) {
        const double bed = planet.topography.elevation[cell];
        if (bed >= stage) break;
        const double inCell = std::min(remaining, (stage - bed) * planet.grid->area[cell]);
        planet.hydrology.freshwaterCellM3[cell] = inCell;
        planet.hydrology.freshwaterLevel[cell] = stage;
        remaining -= inCell;
    }
    planet.hydrology.freshwaterCellM3[lake.floor.front()] += remaining;
}

double yearsToRecede(const Pond& pond, double targetVolume) {
    double volume = pond.water.volume;
    double years = 0.0;
    auto layer = terraceAbove(pond.terraces, volume) - 1;
    if (volume == layer->volume && layer != pond.terraces.begin()) --layer;
    for (; volume > targetVolume; --layer) {
        const double rate = layer->loss - pond.basin.inflow;
        if (rate <= 0.0) return std::numeric_limits<double>::infinity();
        const double boundary = std::max(targetVolume, layer->volume);
        years += (volume - boundary) / rate;
        volume = boundary;
        if (layer == pond.terraces.begin()) break;
    }
    return years;
}

} // namespace derivean::hydrology::detail
