#pragma once

#include "regional-surface-relief/fn/ReadRegionalSurfaceElevation.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/ComputeRadialSurfaceElevation.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline glm::dvec2 readSurfaceVoxelCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) / static_cast<double>(surfaceCellsPerMeter);
}

[[nodiscard]] inline SurfaceVoxelColumn makeSurfaceVoxelColumn(double volumeChangeCubicMetersPerSquareMeter,
                                                               double radiusMeters) noexcept {
    const double height = computeRadialSurfaceElevationMeters(volumeChangeCubicMetersPerSquareMeter, radiusMeters);
    return {static_cast<std::int32_t>(std::llround(height * surfaceVoxelLayersPerMeter)),
            volumeChangeCubicMetersPerSquareMeter};
}

[[nodiscard]] inline double surfaceVoxelColumnElevationMeters(const SurfaceVoxelColumn& column) noexcept {
    return column.topLayer * surfaceVoxelHeightMeters;
}

[[nodiscard]] inline double sampleSurfaceReliefElevationMeters(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, double radiusMeters,
    std::optional<glm::dvec3> regionalVoxelDirection = std::nullopt) noexcept {
    return relief.regions ? readRegionalSurfaceElevationMeters(
                                *relief.regions, regionalVoxelDirection.value_or(surfaceDirection), radiusMeters)
                          : surfaceVoxelColumnElevationMeters(relief.reference);
}

} // namespace derivean::engine::surfaceExplorer
