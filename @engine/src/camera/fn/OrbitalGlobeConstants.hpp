#pragma once

#include <algorithm>
#include <glm/vec2.hpp>

namespace derivean::engine::camera {

inline constexpr float orbitalGlobeRenderRadius = 6.371f;
inline constexpr float orbitalGlobeNearPlaneDistanceUnits = 0.05f;
inline constexpr float orbitalGlobeFarPlaneDistanceUnits = 200.0f;

// 2:1 equirectangular map scale in clip space, preserving true 2:1 aspect ratio inside any viewport.
[[nodiscard]] inline glm::vec2 computeOrbitalFlatMapScale(float viewportAspectRatio, float flatZoom) noexcept {
    const float safeAspect = std::max(viewportAspectRatio, 0.05f);
    const float safeZoom = std::clamp(flatZoom, 0.5f, 12.0f);
    constexpr float targetMapAspect = 2.0f;
    if (safeAspect >= targetMapAspect) {
        return glm::vec2{(targetMapAspect / safeAspect) * safeZoom, safeZoom};
    }
    return glm::vec2{safeZoom, (safeAspect / targetMapAspect) * safeZoom};
}

} // namespace derivean::engine::camera
