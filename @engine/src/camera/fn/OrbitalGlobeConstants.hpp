#pragma once

#include <algorithm>
#include <cmath>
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
inline constexpr float minimumOrbitalDistanceMultiplier = 1.0012f;
inline constexpr float maximumOrbitalDistanceUnits = 200.0f;
inline constexpr double minimumOrbitalZoom = 0.35;
inline constexpr double maximumOrbitalZoom = 4096.0;
inline constexpr float maximumOrbitalFlatZoom = 1024.0f;

[[nodiscard]] inline float computeOrbitalNearPlaneDistanceUnits(
    float orbitalDistanceUnits, float globeRadiusUnits = orbitalGlobeRenderRadius) noexcept {
    const float rawAltitude = orbitalDistanceUnits - globeRadiusUnits;
    const float altitudeUnits = std::isfinite(rawAltitude) ? std::max(0.0f, rawAltitude) : 0.0f;
    return std::min(orbitalGlobeNearPlaneDistanceUnits, std::max(1.0e-4f, 0.25f * altitudeUnits));
}

// Edge-to-edge "cover" 2:1 equirectangular map scale in clip space: fills 100% of every viewport
// with zero black borders (scaleX >= 1 and scaleY >= 1 at flatZoom = 1) while preserving true 2:1 aspect ratio.
[[nodiscard]] inline glm::vec2 computeOrbitalFlatMapScale(float viewportAspectRatio, float flatZoom) noexcept {
    const float effectiveAspectRatio = std::isfinite(viewportAspectRatio) ? std::max(0.25f, viewportAspectRatio) : 1.0f;
    const float clampedZoom = std::isfinite(flatZoom) ? std::clamp(flatZoom, 1.0f, maximumOrbitalFlatZoom) : 1.0f;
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

// Scales orbital globe drag rotation geometrically by orbital altitude above the surface so dragging
// tracks the visible terrain 1:1 at every zoom level while capping at pi / min(width, height) when zoomed out.
[[nodiscard]] inline double computeOrbitalGlobeDragRadiansPerPixel(float orbitalDistanceUnits,
                                                                   float verticalFieldOfViewRadians,
                                                                   int viewportWidthPixels,
                                                                   int viewportHeightPixels) noexcept {
    constexpr double minimumRadiansPerPixel = 1.0e-7;
    const double safeWidth = static_cast<double>(std::max(1, viewportWidthPixels));
    const double safeHeight = static_cast<double>(std::max(1, viewportHeightPixels));
    const double maximumRadiansPerPixel = std::numbers::pi / std::min(safeWidth, safeHeight);
    const double rawAltitudeRatio =
        (static_cast<double>(orbitalDistanceUnits) - static_cast<double>(orbitalGlobeRenderRadius)) /
        static_cast<double>(orbitalGlobeRenderRadius);
    const double altitudeRatio = std::isfinite(rawAltitudeRatio) ? std::max(0.0005, rawAltitudeRatio) : 1.0;
    const double safeFieldOfView = std::isfinite(verticalFieldOfViewRadians)
                                       ? static_cast<double>(verticalFieldOfViewRadians)
                                       : static_cast<double>(defaultOrbitalVerticalFieldOfViewRadians);
    const double geometricRadiansPerPixel = (2.0 * std::tan(0.5 * safeFieldOfView) * altitudeRatio) / safeHeight;
    return std::isfinite(geometricRadiansPerPixel)
               ? std::clamp(geometricRadiansPerPixel, minimumRadiansPerPixel, maximumRadiansPerPixel)
               : minimumRadiansPerPixel;
}

} // namespace derivean::engine::camera
