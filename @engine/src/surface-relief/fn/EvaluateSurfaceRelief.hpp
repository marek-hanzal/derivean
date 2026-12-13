#pragma once

#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline glm::dvec2 readSurfaceVoxelCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) / static_cast<double>(surfaceCellsPerMeter);
}

[[nodiscard]] inline SurfaceVoxelColumn sampleSurfaceVoxelColumn(const SurfaceRelief& relief,
                                                                 glm::dvec3 surfaceDirection) noexcept {
    return relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
               ? readPlanetarySurfaceVoxelColumn(*relief.planetaryCells, surfaceDirection)
               : relief.reference;
}

[[nodiscard]] inline double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                               double /*radiusMeters*/ = 0.0) noexcept {
    return surfaceVoxelColumnElevationMeters(sampleSurfaceVoxelColumn(relief, surfaceDirection));
}

} // namespace derivean::engine::surfaceExplorer
