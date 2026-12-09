#pragma once

#include "camera/type/CameraState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <optional>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] SurfaceExplorer placeSurfaceExplorer(glm::dvec3 unitDirection) noexcept;
[[nodiscard]] glm::dvec3 surfaceExplorerDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept;
[[nodiscard]] std::optional<glm::dvec3> pickSurfaceDestination(const camera::CameraState& camera,
    glm::vec2 normalizedPointer, float aspectRatio) noexcept;

} // namespace derivean::engine::surfaceExplorer
