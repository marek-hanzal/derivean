#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasPlanetarySurfaceRelief(const SurfaceRelief* relief) noexcept {
    return relief != nullptr && relief->planetaryCells.has_value() && relief->planetaryCells->grid != nullptr &&
           relief->planetaryCells->grid->totalCellCount > 0U;
}

// Re-express the same physical position and steering frame on the planet-fixed tangent chart.
// Returns true when the active chart anchor changed.
bool alignTerrainChart(SurfaceExplorer& explorer, double radiusMeters) noexcept;

[[nodiscard]] SurfaceExplorer relocateOnTerrainChart(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                                     double radiusMeters) noexcept;

// Computes tangent slide directions along a chart cut when a step is blocked at a chart boundary.
[[nodiscard]] std::array<glm::dvec2, 2> computeChartSlideVelocities(const SurfaceExplorer& from,
                                                                    const SurfaceExplorer& to,
                                                                    glm::dvec2 velocity) noexcept;

} // namespace derivean::engine::surfaceExplorer
