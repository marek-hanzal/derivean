#include "sphere/fn/SphereSurfacePhase.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/WaterPhase.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;

double mantleAnomaly(const SpherePlanet& planet, size_t cell) {
    if (planet.mantleCellSamples && !planet.mantle.temp.empty())
        return interpolateMantle((*planet.mantleCellSamples)[cell], planet.mantle.temp);
    return planet.mantleTemp.empty() ? 0.0 : planet.mantleTemp[cell];
}

double meanPositive(double a, double b) {
    // Integrate the positive driving pressure along a linear transition.
    const double high = std::max(a, b), low = std::min(a, b);
    if (high <= 0.0) return 0.0;
    if (low >= 0.0) return std::midpoint(low, high);
    return 0.5 * high * (high / (high - low));
}

double saturationPressure(double kelvin) {
    if (kelvin >= WaterCriticalKelvin) return WaterCriticalPressurePa;
    return waterPhaseAt(kelvin, std::numeric_limits<double>::infinity()).vaporPa;
}

double condensationDrive(double t0, double t1, double p0, double p1) {
    if (t0 > t1) {
        std::swap(t0, t1);
        std::swap(p0, p1);
    }
    if (t0 >= WaterCriticalKelvin) return 0.0;
    const double atCold = p0 - saturationPressure(t0);
    if (t1 <= WaterCriticalKelvin) return meanPositive(atCold, p1 - saturationPressure(t1));

    // Only the subcritical part of the interval supports a liquid phase.
    const double fraction = (WaterCriticalKelvin - t0) / (t1 - t0);
    const double atCritical = std::lerp(p0, p1, fraction) - WaterCriticalPressurePa;
    return fraction * meanPositive(atCold, atCritical);
}

void condense(SpherePlanet& planet, std::span<double> weights, double amount) {
    double weight = std::accumulate(weights.begin(), weights.end(), 0.0);
    auto anchor = std::max_element(weights.begin(), weights.end());
    if (weight <= 0.0) {
        // The bulk solve can condense after releasing interior water even when
        // the resolved surface is momentarily at saturation. Place this water
        // at the coldest available surface, dividing ties according to area.
        const auto temperatureAt = [&](size_t i) {
            return planet.surfaceKelvin + planet.state.surfaceThermalResponse * mantleAnomaly(planet, i);
        };
        double coldest = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < weights.size(); ++i) coldest = std::min(coldest, temperatureAt(i));
        for (size_t i = 0; i < weights.size(); ++i)
            if (temperatureAt(i) == coldest) weights[i] = planet.grid->area[i];
        weight = std::accumulate(weights.begin(), weights.end(), 0.0);
        anchor = std::max_element(weights.begin(), weights.end());
    }
    const auto deposit = [&](size_t cell, double volume) {
        double& marine = planet.marineCellM3[cell];
        if (marine > 0.0) marine += volume;
        else planet.freshwaterCellM3[cell] += volume;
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

void evaporate(SpherePlanet& planet, std::span<double> remaining, std::span<double> weights,
               double amount, double roundoff) {
    const double taken = withdrawSphereLiquid(remaining, weights, amount);
    if (amount - taken > roundoff) {
        // The bulk interval can demand more than the cells with a local
        // deficit hold. Take the balance across the remaining exposed area.
        for (size_t i = 0; i < weights.size(); ++i) weights[i] = planet.grid->area[i];
        withdrawSphereLiquid(remaining, weights, amount - taken);
    }
    for (size_t i = 0; i < remaining.size(); ++i) {
        double& marine = planet.marineCellM3[i];
        double& fresh = planet.freshwaterCellM3[i];
        if (remaining[i] == marine + fresh) continue;
        // Marine occupies the upper surface wherever both stocks are present.
        marine = std::max(0.0, remaining[i] - fresh);
        fresh = std::min(fresh, remaining[i]);
    }
}

} // namespace

double withdrawSphereLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3) {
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

SurfacePhaseBoundary sphereSurfacePhaseBoundary(const SpherePlanet& planet) {
    constexpr double PaPerBar = 100'000.0;
    const auto dry = DryGasColumn{planet.state.co2Bar * PaPerBar, planet.state.oxygenBar * PaPerBar};
    const double vaporPa = gasPressures(dry, vaporWaterVolume(planet) * (LiquidEquivalentDensity / PlanetArea)).vaporPa;
    return {planet.surfaceWater, vaporPa, planet.surfaceKelvin, planet.state.surfaceThermalResponse};
}

void exchangeSphereSurfacePhase(SpherePlanet& planet, SurfacePhaseBoundary before, Workers* workers) {
    const auto after = sphereSurfacePhaseBoundary(planet);
    const double liquidAfter = after.liquidM3;
    if (liquidAfter <= 0.0) {
        std::fill(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
        std::fill(planet.freshwaterCellM3.begin(), planet.freshwaterCellM3.end(), 0.0);
        planet.freshwaterVolume = 0.0;
        return;
    }
    const double change = liquidAfter - before.liquidM3;
    const double roundoff = 8.0 * std::numeric_limits<double>::epsilon()
                          * std::max({planet.ledger.waterInventory, before.liquidM3, liquidAfter});
    if (std::abs(change) <= roundoff) return;

    const auto& grid = *planet.grid;
    const auto n = size_t(grid.cells);
    if (n == 0) return;
    const bool condensing = change > 0.0;
    std::vector<double> weights(n), exposed(condensing ? 0 : n);
    const auto assignWeights = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            if (!condensing) {
                exposed[i] = planet.marineCellM3[i] + planet.freshwaterCellM3[i];
                if (exposed[i] <= 0.0) continue;
            }
            const double anomaly = mantleAnomaly(planet, i);
            const double t0 = before.kelvin + before.thermalResponse * anomaly;
            const double t1 = after.kelvin + after.thermalResponse * anomaly;
            if (condensing) {
                weights[i] = grid.area[i] * condensationDrive(t0, t1, before.vaporPa, after.vaporPa);
            } else {
                weights[i] = grid.area[i] * meanPositive(saturationPressure(t0) - before.vaporPa,
                                                          saturationPressure(t1) - after.vaporPa);
            }
        }
    };
    if (workers && n >= 4096) workers->parallelFor(grid.cells, assignWeights, 2048);
    else assignWeights(0, grid.cells);
    if (condensing) condense(planet, weights, change);
    else evaporate(planet, exposed, weights, -change, roundoff);
    planet.freshwaterVolume = std::accumulate(planet.freshwaterCellM3.begin(), planet.freshwaterCellM3.end(), 0.0);
}

} // namespace derivean::sim
