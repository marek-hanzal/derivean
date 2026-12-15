#pragma once

#include <algorithm>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::camera {

inline constexpr float orbitalGlobeRenderRadius = 6.371f;
inline constexpr float orbitalGlobeNearPlaneDistanceUnits = 0.05f;
inline constexpr float orbitalGlobeFarPlaneDistanceUnits = 400.0f;
inline constexpr float defaultOrbitalVerticalFieldOfViewDegrees = 32.0f;
inline constexpr float defaultOrbitalVerticalFieldOfViewRadians =
    defaultOrbitalVerticalFieldOfViewDegrees * std::numbers::pi_v<float> / 180.0f;
// Scaled from the legacy 62-degree / 3.15 R framing by tan(31 deg) / tan(16 deg) (~2.09545)
// so the planet spans the same comfortable screen height at zoom = 1.0 while eliminating
// wide-angle horizontal stretching of off-axis bodies like the Moon.
inline constexpr float defaultOrbitalDistanceMultiplier = 6.60f;
inline constexpr float defaultOrbitalDistanceUnits = orbitalGlobeRenderRadius * defaultOrbitalDistanceMultiplier;
inline constexpr float minimumOrbitalDistanceMultiplier = 1.18f;
inline constexpr float maximumOrbitalDistanceUnits = 200.0f;

// Edge-to-edge "cover" 2:1 equirectangular map scale in clip space: fills 100% of every viewport
// with zero black borders (scaleX >= 1 and scaleY >= 1 at flatZoom = 1) while preserving true 2:1 aspect ratio.
[[nodiscard]] inline glm::vec2 computeOrbitalFlatMapScale(float viewportAspectRatio, float flatZoom) noexcept {
    const float effectiveAspectRatio = std::max(viewportAspectRatio, 0.25f);
    const float clampedZoom = std::clamp(flatZoom, 1.0f, 8.0f);
    const float baseHalfHeight = std::max(1.0f, effectiveAspectRatio * 0.5f);
    const float verticalScale = baseHalfHeight * clampedZoom;
    const float horizontalScale = std::max(clampedZoom, verticalScale * 2.0f / effectiveAspectRatio);
    return glm::vec2{horizontalScale, verticalScale};
}

[[nodiscard]] inline float clampOrbitalFlatMapCenterLatitude(float centerLatitudeRadians,
                                                             float verticalProjectionScale) noexcept {
    constexpr float poleLatitudeRadians = std::numbers::pi_v<float> * 0.5f;
    // One viewport half-height spans the inverse projection scale in fractions of a pole latitude.
    const float maximumCenterLatitudeRadians =
        poleLatitudeRadians * std::max(0.0f, 1.0f - 1.0f / std::max(verticalProjectionScale, 1.0f));
    return std::clamp(centerLatitudeRadians, -maximumCenterLatitudeRadians, maximumCenterLatitudeRadians);
}

} // namespace derivean::engine::camera
