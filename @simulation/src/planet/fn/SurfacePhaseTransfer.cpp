#include "planet/fn/SurfacePhaseInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "mantle/fn/Mantle.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace derivean::planet {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;

} // namespace

double mantleAnomalyAt(const Planet& planet, size_t cell) {
    if (planet.mantleCellSamples && !planet.mantle.temp.empty())
        return mantle::interpolateMantle((*planet.mantleCellSamples)[cell], planet.mantle.temp);
    return planet.mantleTemp.empty() ? 0.0 : planet.mantleTemp[cell];
}

double meanPositiveDrive(double a, double b) {
    // Integrate the positive driving pressure along a linear transition.
    const double high = std::max(a, b), low = std::min(a, b);
    if (high <= 0.0) return 0.0;
    if (low >= 0.0) return std::midpoint(low, high);
    return 0.5 * high * (high / (high - low));
}

double phaseSaturationPressure(double kelvin) {
    return kelvin >= radiation::WaterCriticalKelvin
        ? radiation::saturatedWaterPressurePa(kelvin)
        : radiation::waterPhaseAt(kelvin, std::numeric_limits<double>::infinity()).vaporPa;
}

double condensationDrive(double t0, double t1, double p0, double p1) {
    if (t0 > t1) {
        std::swap(t0, t1);
        std::swap(p0, p1);
    }
    if (t0 >= radiation::WaterCriticalKelvin) return 0.0;
    const double atCold = p0 - phaseSaturationPressure(t0);
    if (t1 <= radiation::WaterCriticalKelvin) return meanPositiveDrive(atCold, p1 - phaseSaturationPressure(t1));

    // Only the subcritical part of the interval supports a liquid phase.
    const double fraction = (radiation::WaterCriticalKelvin - t0) / (t1 - t0);
    const double atCritical = std::fma(fraction, p1 - p0, p0) - radiation::WaterCriticalPressurePa;
    return fraction * meanPositiveDrive(atCold, atCritical);
}

void condenseSurfaceLiquid(Planet& planet, std::span<double> weights, double amount,
                           double poleEquatorSpanK, double meanRawOffset, double refElev, bool hasElev) {
    double weight = std::accumulate(weights.begin(), weights.end(), 0.0);
    auto anchor = std::max_element(weights.begin(), weights.end());
    if (weight <= 0.0) {
        // The bulk solve can condense after releasing interior water even when
        // the resolved surface is momentarily at saturation. Place this water
        // at the coldest available surface (including latitudinal & elevation climate offset),
        // dividing ties according to area.
        const auto& grid = *planet.grid;
        constexpr double ClimateLapseKPerM = 0.0065;
        const auto temperatureAt = [&](size_t i) {
            double climateOffset = 0.0;
            if (poleEquatorSpanK > 0.0) {
                const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
                const double elevAboveSea = hasElev ? std::max(0.0, double(planet.topography.elevation[i]) - refElev) : 0.0;
                climateOffset = (poleEquatorSpanK * cosLat - ClimateLapseKPerM * elevAboveSea) - meanRawOffset;
            }
            return planet.climate.surfaceKelvin + climateOffset + planet.state.surfaceThermalResponse * mantleAnomalyAt(planet, i);
        };
        double coldest = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < weights.size(); ++i) coldest = std::min(coldest, temperatureAt(i));
        for (size_t i = 0; i < weights.size(); ++i)
            if (temperatureAt(i) == coldest) weights[i] = planet.grid->area[i];
        weight = std::accumulate(weights.begin(), weights.end(), 0.0);
        anchor = std::max_element(weights.begin(), weights.end());
    }
    const auto deposit = [&](size_t cell, double volume) {
        double& marine = planet.ocean.marineCellM3[cell];
        if (marine > 0.0) marine += volume;
        else planet.hydrology.freshwaterCellM3[cell] += volume;
    };
    const size_t remainderCell = size_t(anchor - weights.begin());
    double placed = 0.0;
    for (size_t i = 0; i < weights.size(); ++i) {
        if (i == remainderCell || weights[i] <= 0.0) continue;
        const double volume = amount * (weights[i] / weight);
        deposit(i, volume);
        placed += volume;
    }
    deposit(remainderCell, amount - placed);
}

void evaporateSurfaceLiquid(Planet& planet, std::span<double> remaining, std::span<double> weights,
                            double amount, double roundoff) {
    const double taken = withdrawLiquid(remaining, weights, amount);
    if (amount - taken > roundoff) {
        // The bulk interval can demand more than the cells with a local
        // deficit hold. Take the balance across the remaining exposed area.
        for (size_t i = 0; i < weights.size(); ++i) weights[i] = planet.grid->area[i];
        withdrawLiquid(remaining, weights, amount - taken);
    }
    for (size_t i = 0; i < remaining.size(); ++i) {
        double& marine = planet.ocean.marineCellM3[i];
        double& fresh = planet.hydrology.freshwaterCellM3[i];
        const double total = marine + fresh;
        if (remaining[i] == total) continue;
        // Buoyant freshwater (1000 kg/m^3) floats atop denser saline marine water (1025 kg/m^3),
        // so surface evaporation draws down overlying freshwater before underlying marine water.
        const double lost = std::max(0.0, total - remaining[i]);
        const double takeFresh = std::min(fresh, lost);
        fresh -= takeFresh;
        marine = std::max(0.0, marine - (lost - takeFresh));
    }
}

double withdrawLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3) {
    if (stock.size() != weights.size()) throw std::invalid_argument("liquid weights do not match the stocks");
    if (!(requestedM3 > 0.0)) return 0.0;
    const auto eligible = [&](size_t i) { return stock[i] > 0.0 && weights[i] > 0.0; };
    double capacity = 0.0, weight = 0.0;
    double firstEmpty = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < stock.size(); ++i) {
        if (!eligible(i)) continue;
        capacity += stock[i];
        weight += weights[i];
        firstEmpty = std::min(firstEmpty, stock[i] / weights[i]);
    }
    if (capacity <= 0.0) return 0.0;
    if (requestedM3 >= capacity) {
        for (size_t i = 0; i < stock.size(); ++i)
            if (eligible(i)) stock[i] = 0.0;
        return capacity;
    }

    double scale = requestedM3 / weight;
    if (scale > firstEmpty) {
        struct Breakpoint {
            size_t cell;
            double emptyScale;
            double remainingWeight{};
        };
        // Find the waterline at which the requested withdrawal is reached.
        // Sorting is only needed when at least one column will empty.
        std::vector<Breakpoint> ordered;
        ordered.reserve(stock.size());
        for (size_t i = 0; i < stock.size(); ++i)
            if (eligible(i)) ordered.push_back({i, stock[i] / weights[i]});
        std::sort(ordered.begin(), ordered.end(), [](const Breakpoint& a, const Breakpoint& b) {
            if (a.emptyScale != b.emptyScale) return a.emptyScale < b.emptyScale;
            return a.cell < b.cell;
        });
        double suffix = 0.0;
        for (auto item = ordered.rbegin(); item != ordered.rend(); ++item) {
            suffix += weights[item->cell];
            item->remainingWeight = suffix;
        }
        double remainingM3 = requestedM3;
        for (const auto& item : ordered) {
            scale = remainingM3 / item.remainingWeight;
            if (scale <= item.emptyScale) break;
            remainingM3 -= stock[item.cell];
        }
    }

    double removed = 0.0;
    for (size_t i = 0; i < stock.size() && removed < requestedM3; ++i) {
        if (!eligible(i)) continue;
        const double before = stock[i];
        stock[i] -= std::min({stock[i], scale * weights[i], requestedM3 - removed});
        removed += before - stock[i];
    }
    return removed;
}

SurfacePhaseBoundary surfacePhaseBoundary(const Planet& planet) {
    constexpr double PaPerBar = 100'000.0;
    const auto dry = radiation::DryGasColumn{planet.state.co2Bar * PaPerBar, planet.state.oxygenBar * PaPerBar};
    const double vaporPa = radiation::gasPressures(dry, vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / PlanetArea)).vaporPa;
    return {planet.ocean.surfaceWater, vaporPa, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse};
}

} // namespace derivean::planet
