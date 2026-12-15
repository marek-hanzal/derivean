#pragma once

#include <algorithm>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::camera {

inline constexpr float orbitalGlobeRenderRadius = 6.371f;
inline constexpr float orbitalGlobeNearPlaneDistanceUnits = 0.05f;
inline constexpr float orbitalGlobeFarPlaneDistanceUnits = 200.0f;

// 2:1 equirectangular map scale in clip space, preserving true 2:1 aspect ratio inside any viewport.
[[nodiscard]] inline glm::vec2 computeOrbitalFlatMapScale(float viewportAspectRatio, float flatZoom) noexcept {
    const float effectiveAspectRatio = std::max(viewportAspectRatio, 0.25f);
    const float clampedZoom = std::clamp(flatZoom, 1.0f, 8.0f);
    const float baseHalfHeight = std::min(0.84f, 0.92f * effectiveAspectRatio * 0.5f);
    const float verticalScale = baseHalfHeight * clampedZoom;
    const float horizontalScale = verticalScale * 2.0f / effectiveAspectRatio;
    return glm::vec2{horizontalScale, verticalScale};
}

[[nodiscard]] inline float clampOrbitalFlatMapCenterLatitude(float centerLatitudeRadians,
                                                             float verticalProjectionScale) noexcept {
    constexpr float poleLatitudeRadians = std::numbers::pi_v<float> * 0.5f;
    // One viewport half-height spans the inverse projection scale in fractions of a pole latitude.
    const float maximumCenterLatitudeRadians =
        poleLatitudeRadians * (1.0f - 1.0f / std::max(verticalProjectionScale, 1.0f));
    return std::clamp(centerLatitudeRadians, -maximumCenterLatitudeRadians, maximumCenterLatitudeRadians);
}

} // namespace derivean::engine::camera
