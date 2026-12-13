#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasDetailedTerrain(const SurfaceRelief* relief) noexcept {
    return relief && relief->planetaryCells && relief->planetaryCells->terrain;
}

// Re-express the same physical position and steering frame. Returns true on a chart change.
bool alignTerrainChart(SurfaceExplorer& explorer, double radiusMeters) noexcept;

[[nodiscard]] SurfaceExplorer relocateOnTerrainChart(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                                     double radiusMeters) noexcept;

} // namespace derivean::engine::surfaceExplorer
