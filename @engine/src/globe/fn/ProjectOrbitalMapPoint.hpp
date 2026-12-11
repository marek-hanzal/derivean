#pragma once

#include "camera/schema/CameraState.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::globe {

[[nodiscard]] glm::vec2 projectFlatMapPoint(const camera::CameraState& camera, glm::vec2 mapScale,
                                            glm::dvec3 unitDirection) noexcept;

// Uses the visible face of the globe or flat map and returns top-left normalized screen coordinates.
[[nodiscard]] std::optional<glm::vec2> projectOrbitalMapPoint(const camera::CameraState& camera, float aspectRatio,
                                                              glm::dvec3 unitDirection) noexcept;

} // namespace derivean::engine::globe
