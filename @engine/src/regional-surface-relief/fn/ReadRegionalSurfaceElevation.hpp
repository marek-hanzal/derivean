#pragma once

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-deformation/fn/SampleRegionalLidVolumeCorrection.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/ComputeRadialSurfaceElevation.hpp"

#include <cmath>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double readRegionalSurfaceElevationMeters(const RegionalSurfaceRelief& relief, std::size_t region,
                                                               glm::dvec3 direction, double radiusMeters) noexcept {
    const auto& column = relief.columns[region];
    double correction = 0.0;
    for (const auto& deformation : relief.lidDeformations) {
        correction += sampleRegionalLidVolumeCorrection(deformation, region, direction, radiusMeters);
    }
    if (correction == 0.0) {
        return column.topLayer * surfaceVoxelHeightMeters;
    }
    const double elevation =
        computeRadialSurfaceElevationMeters(column.volumeChangeCubicMetersPerSquareMeter + correction, radiusMeters);
    return std::round(elevation * surfaceVoxelLayersPerMeter) * surfaceVoxelHeightMeters;
}

[[nodiscard]] inline double readRegionalSurfaceElevationMeters(const RegionalSurfaceRelief& relief,
                                                               glm::dvec3 direction, double radiusMeters) {
    const auto region =
        ::derivean::simulation::postImpact::locatePostImpactPlanetRegion({direction.x, direction.y, direction.z});
    return readRegionalSurfaceElevationMeters(relief, region, direction, radiusMeters);
}

} // namespace derivean::engine::surfaceExplorer
