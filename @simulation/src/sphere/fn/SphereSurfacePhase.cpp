// Surface condensation, evaporation, freshwater-first drawdown and lava-edge boiling (302 lines).
#include "sphere/fn/SphereSurfacePhase.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Water.hpp"
#include "mantle/fn/Mantle.hpp"
#include "sphere/fn/PlanetWater.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "planet/type/Planet.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;

double mantleAnomaly(const planet::Planet& planet, size_t cell) {
    if (planet.mantleCellSamples && !planet.mantle.temp.empty())
        return mantle::interpolateMantle((*planet.mantleCellSamples)[cell], planet.mantle.temp);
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
    const double atCold = p0 - saturationPressure(t0);
    if (t1 <= radiation::WaterCriticalKelvin) return meanPositive(atCold, p1 - saturationPressure(t1));

    // Only the subcritical part of the interval supports a liquid phase.
    const double fraction = (radiation::WaterCriticalKelvin - t0) / (t1 - t0);
    const double atCritical = std::fma(fraction, p1 - p0, p0) - radiation::WaterCriticalPressurePa;
    return fraction * meanPositive(atCold, atCritical);
}

void condense(planet::Planet& planet, std::span<double> weights, double amount,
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
            return planet.climate.surfaceKelvin + climateOffset + planet.state.surfaceThermalResponse * mantleAnomaly(planet, i);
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

void evaporate(planet::Planet& planet, std::span<double> remaining, std::span<double> weights,
               double amount, double roundoff) {
    const double taken = withdrawSphereLiquid(remaining, weights, amount);
    if (amount - taken > roundoff) {
        // The bulk interval can demand more than the cells with a local
        // deficit hold. Take the balance across the remaining exposed area.
        for (size_t i = 0; i < weights.size(); ++i) weights[i] = planet.grid->area[i];
        withdrawSphereLiquid(remaining, weights, amount - taken);
    }
    for (size_t i = 0; i < remaining.size(); ++i) {
        double& marine = planet.ocean.marineCellM3[i];
        double& fresh = planet.hydrology.freshwaterCellM3[i];
        const double total = marine + fresh;
        if (remaining[i] == total) continue;
        // Buoyant freshwater (1000 kg/m³) floats atop denser saline marine water (1025 kg/m³),
        // so surface evaporation draws down overlying freshwater before underlying marine water.
        const double lost = std::max(0.0, total - remaining[i]);
        const double takeFresh = std::min(fresh, lost);
        fresh -= takeFresh;
        marine = std::max(0.0, marine - (lost - takeFresh));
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

SurfacePhaseBoundary sphereSurfacePhaseBoundary(const planet::Planet& planet) {
    constexpr double PaPerBar = 100'000.0;
    const auto dry = radiation::DryGasColumn{planet.state.co2Bar * PaPerBar, planet.state.oxygenBar * PaPerBar};
    const double vaporPa = radiation::gasPressures(dry, vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / PlanetArea)).vaporPa;
    return {planet.ocean.surfaceWater, vaporPa, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse};
}

void exchangeSphereSurfacePhase(planet::Planet& planet, SurfacePhaseBoundary before, core::Workers* workers) {
    const auto after = sphereSurfacePhaseBoundary(planet);
    const double liquidAfter = after.liquidM3;
    if (liquidAfter <= 0.0) {
        std::fill(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
        std::fill(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        planet.hydrology.freshwaterVolume = 0.0;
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
    const bool hasElev = planet.topography.elevation.size() == n;
    // Derive the local latitudinal + elevation climate temperature offset strictly from
    // committed fields (cos(lat), elevation, surface pressure) so condensation preferentially
    // seeds cool polar/high-latitude basins and evaporation preferentially draws from warm
    // tropical seas without depending on publishSurface-only climate caches (seek-deterministic).
    const double pBar = std::max(0.05, planet.state.surfacePressurePa * 1.0e-5);
    const double poleEquatorSpanK = planet.climate.surfaceKelvin < radiation::WaterCriticalKelvin
        ? 45.0 / (1.0 + 0.35 * std::sqrt(pBar))
        : 0.0;
    constexpr double ClimateLapseKPerM = 0.0065;
    const double refElev = (planet.ocean.seaLevel != ocean::DryWaterLevel && std::isfinite(planet.ocean.seaLevel)) ? planet.ocean.seaLevel : 0.0;
    double meanRawOffset = 0.0, areaSum = 0.0;
    if (poleEquatorSpanK > 0.0) {
        for (size_t i = 0; i < n; ++i) {
            const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double elevAboveSea = hasElev ? std::max(0.0, double(planet.topography.elevation[i]) - refElev) : 0.0;
            const double raw = poleEquatorSpanK * cosLat - ClimateLapseKPerM * elevAboveSea;
            meanRawOffset += raw * grid.area[i];
            areaSum += grid.area[i];
        }
        if (areaSum > 0.0) meanRawOffset /= areaSum;
    }
    const bool hasMagma = planet.crust.magmaticCrust.size() == n;
    const double boilK = std::max(273.16, planet.state.boilingKelvin);
    struct SurfacePhaseScratch {
        std::vector<double> weights, exposed;
    };
    static thread_local SurfacePhaseScratch tlsScratch;
    tlsScratch.weights.assign(n, 0.0);
    tlsScratch.exposed.assign(condensing ? 0 : n, 0.0);
    auto& weights = tlsScratch.weights;
    auto& exposed = tlsScratch.exposed;
    const auto assignWeights = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            if (!condensing) {
                exposed[idx] = planet.ocean.marineCellM3[idx] + planet.hydrology.freshwaterCellM3[idx];
                if (exposed[idx] <= 0.0) continue;
            }
            const double anomaly = mantleAnomaly(planet, idx);
            double climateOffset = 0.0;
            if (poleEquatorSpanK > 0.0) {
                const double z = std::clamp(std::abs(grid.centre[idx].z), 0.0, 1.0);
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
                const double elevAboveSea = hasElev ? std::max(0.0, double(planet.topography.elevation[idx]) - refElev) : 0.0;
                climateOffset = (poleEquatorSpanK * cosLat - ClimateLapseKPerM * elevAboveSea) - meanRawOffset;
            }
            double t0 = before.kelvin + climateOffset + before.thermalResponse * anomaly;
            double t1 = after.kelvin + climateOffset + after.thermalResponse * anomaly;

            // Active lava pools and ocean-rim cells bordering active lava pools transfer
            // hydrothermal boiling heat into adjacent ocean water (Lister 1974; Hardee 1980),
            // elevating local evaporation drive right at the lava-ocean contact edge.
            if (!condensing && hasMagma) {
                const double localLavaM = planet.crust.magmaticCrust[idx].lava.volume / std::max(grid.area[idx], 1.0);
                double edgeHeat = std::clamp(localLavaM / 10.0, 0.0, 1.0);
                if (edgeHeat < 1.0) {
                    const uint8_t deg = grid.degree[idx];
                    double nbrLava = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) {
                        const size_t nb = size_t(grid.neighbors[idx][k]);
                        const double nbLavaM = planet.crust.magmaticCrust[nb].lava.volume / std::max(grid.area[nb], 1.0);
                        if (nbLavaM > 0.0) nbrLava += std::clamp(nbLavaM / 15.0, 0.0, 1.0);
                    }
                    if (deg > 0) edgeHeat = std::max(edgeHeat, 0.65 * (nbrLava / double(deg)));
                }
                if (edgeHeat > 0.0) {
                    const double target0 = std::max(t0, boilK - 5.0);
                    const double target1 = std::max(t1, boilK - 5.0);
                    t0 = std::fma(edgeHeat, target0 - t0, t0);
                    t1 = std::fma(edgeHeat, target1 - t1, t1);
                }
            }
            if (condensing) {
                weights[idx] = grid.area[idx] * condensationDrive(t0, t1, before.vaporPa, after.vaporPa);
            } else {
                weights[idx] = grid.area[idx] * meanPositive(saturationPressure(t0) - before.vaporPa,
                                                            saturationPressure(t1) - after.vaporPa);
            }
        }
    };
    if (workers && n >= 1024) workers->parallelFor(grid.cells, assignWeights, 256);
    else assignWeights(0, grid.cells);
    if (condensing) condense(planet, weights, change, poleEquatorSpanK, meanRawOffset, refElev, hasElev);
    else evaporate(planet, exposed, weights, -change, roundoff);
    planet.hydrology.freshwaterVolume = std::accumulate(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
}

} // namespace derivean::sim
