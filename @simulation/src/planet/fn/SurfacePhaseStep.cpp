#include "planet/fn/SurfacePhaseInternal.hpp"

#include "core/service/Workers.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::planet {

void exchangeSurfacePhase(Planet& planet, SurfacePhaseBoundary before, core::Workers* workers) {
    const auto after = surfacePhaseBoundary(planet);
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
            const double anomaly = mantleAnomalyAt(planet, idx);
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
                weights[idx] = grid.area[idx] * meanPositiveDrive(phaseSaturationPressure(t0) - before.vaporPa,
                                                                  phaseSaturationPressure(t1) - after.vaporPa);
            }
        }
    };
    if (workers && n >= 1024) workers->parallelFor(grid.cells, assignWeights, 256);
    else assignWeights(0, grid.cells);
    if (condensing) condenseSurfaceLiquid(planet, weights, change, poleEquatorSpanK, meanRawOffset, refElev, hasElev);
    else evaporateSurfaceLiquid(planet, exposed, weights, -change, roundoff);
    planet.hydrology.freshwaterVolume = std::accumulate(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
}

} // namespace derivean::planet
