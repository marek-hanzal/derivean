#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] SurfaceExplorer placeSurfaceExplorer(glm::dvec3 unitDirection) noexcept;
[[nodiscard]] SurfaceExplorer relocateSurfaceExplorer(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                                      double radiusMeters) noexcept;
[[nodiscard]] glm::dvec3 surfaceExplorerDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept;

} // namespace derivean::engine::surfaceExplorer
