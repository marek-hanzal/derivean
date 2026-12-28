#pragma once

#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/TwoDimensionalSurfaceWindHelpers.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

// Static per-grid latitude factors precomputed once per VoronoiSphereGrid topology to avoid repeated per-column
// std::asin and 3x std::exp transcendentals across wind evaluations (0-ULP bit-identical).
struct StaticSurfaceWindLatitudeCache {
    std::vector<double> sineLatitude;
    std::vector<double> latitudeRadians;
    std::vector<double> baseEastFactor;
    std::vector<double> baseNorthFactor;
    std::vector<double> normalizedZonalStreamfunctionSample;
    std::vector<double> cellSpacingMeters;
};

[[nodiscard]] inline std::shared_ptr<const StaticSurfaceWindLatitudeCache> acquireStaticSurfaceWindLatitudeCache(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<StaticSurfaceWindLatitudeCache>(grid, [&]() {
        const std::uint32_t cellCount = grid.totalCellCount;
        auto cache = std::make_shared<StaticSurfaceWindLatitudeCache>();
        cache->sineLatitude.resize(cellCount);
        cache->latitudeRadians.resize(cellCount);
        cache->baseEastFactor.resize(cellCount);
        cache->baseNorthFactor.resize(cellCount);
        cache->normalizedZonalStreamfunctionSample.resize(cellCount);
        cache->cellSpacingMeters.resize(cellCount);
        const auto zonalIntegralTable = buildZonalStreamfunctionIntegralTable();
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            const double sineLatitude = std::clamp(grid.cellDirections[index].coordinateY, -1.0, 1.0);
            cache->sineLatitude[index] = sineLatitude;
            cache->latitudeRadians[index] = std::asin(sineLatitude);
            double eastFactor = 0.0;
            double northFactor = 0.0;
            evaluateThreeCellBaseWindFactors(sineLatitude, eastFactor, northFactor);
            cache->baseEastFactor[index] = eastFactor;
            cache->baseNorthFactor[index] = northFactor;
            cache->normalizedZonalStreamfunctionSample[index] =
                sampleZonalStreamfunctionIntegral(zonalIntegralTable, sineLatitude);
            cache->cellSpacingMeters[index] = std::sqrt(std::max(grid.cellAreasSquareMeters[index], 1.0));
        }
        return cache;
    });
}

} // namespace derivean::simulation::columnClimate::detail
