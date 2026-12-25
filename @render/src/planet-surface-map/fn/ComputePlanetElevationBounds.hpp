#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::render::world {

inline constexpr double minimumNegativeElevationScaleMeters = -1500.0;
inline constexpr double minimumPositiveElevationScaleMeters = 2500.0;

// Populates the planet sea-level contour datum (median ocean surface elevation) and the datum-anchored hypsometric
// bounds matching buildElevationDiagnosticLayer so GPU LOD Elevation tiles align exactly with the HUD legend bar.
inline void populatePlanetElevationDatumAndBounds(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& extractedRelief, PlanetSurfaceMap& surfaceMap) {
    const auto selectOrderStatistic = [](std::vector<double>& samples, double fraction) noexcept -> double {
        const std::size_t lastIndex = samples.size() - 1U;
        const auto nthIterator =
            samples.begin() + static_cast<std::ptrdiff_t>(std::floor(fraction * static_cast<double>(lastIndex)));
        std::nth_element(samples.begin(), nthIterator, samples.end());
        return *nthIterator;
    };

    const auto& relief = extractedRelief.relief;
    std::vector<double> finiteElevations;
    finiteElevations.reserve(relief.cellElevationsMeters.size());
    for (double elevationMeters : relief.cellElevationsMeters) {
        if (std::isfinite(elevationMeters)) {
            finiteElevations.push_back(elevationMeters);
        }
    }
    if (!finiteElevations.empty()) {
        surfaceMap.elevationNegativeBoundMeters =
            std::min(selectOrderStatistic(finiteElevations, 0.01), minimumNegativeElevationScaleMeters);
        surfaceMap.elevationPositiveBoundMeters =
            std::max(selectOrderStatistic(finiteElevations, 0.995), minimumPositiveElevationScaleMeters);
    }

    surfaceMap.seaLevelReferenceMeters = 0.0;
    if (!relief.hasAuthoritativeSurfaceWater) {
        return;
    }
    const auto& waterDepths = relief.hydrosphere.cellWaterDepthMeters;
    const auto& waterSurfaces = relief.hydrosphere.cellWaterSurfaceElevationMeters;
    const std::size_t cellCount = std::min(waterDepths.size(), waterSurfaces.size());
    std::vector<double> deepOceanWaterLevels;
    std::vector<double> allWetWaterLevels;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float depthMeters = waterDepths[cellIndex];
        const double surfaceElevationMeters = waterSurfaces[cellIndex];
        if (depthMeters > 0.0f && std::isfinite(surfaceElevationMeters)) {
            allWetWaterLevels.push_back(surfaceElevationMeters);
            if (depthMeters > 10.0f) {
                deepOceanWaterLevels.push_back(surfaceElevationMeters);
            }
        }
    }
    auto& referenceLevels = !deepOceanWaterLevels.empty() ? deepOceanWaterLevels : allWetWaterLevels;
    if (!referenceLevels.empty()) {
        surfaceMap.seaLevelReferenceMeters = selectOrderStatistic(referenceLevels, 0.5);
    }
}

} // namespace derivean::render::world
