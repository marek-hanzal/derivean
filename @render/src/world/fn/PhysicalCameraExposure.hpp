#pragma once

#include "world/schema/CameraExposureAdaptationState.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr float nominalCameraExposureScale = 0.94f;
inline constexpr float maximumOvercastDaylightCameraExposureScale = 2.85f;
inline constexpr float referenceSilicateThermalEmissivity = 0.94f;
inline constexpr double targetAdaptedLinearLuminance = 0.60;
inline constexpr double backgroundSpaceSkyLuminance = 0.005;
inline constexpr double defaultCameraExposureAdaptationTimeConstantSeconds = 0.28;
inline constexpr double cameraExposureTeleportSnapDistanceMeters = 20.0;
inline constexpr double maximumContinuousExposureDeltaSeconds = 1.5;

// Evaluates CIE Rec. 709 linear luminance from linear sRGB color components.
[[nodiscard]] double computeRec709LinearLuminance(const glm::vec3& linearColor) noexcept;

// Evaluates photographic center-weighted metering sensitivity across normalized viewport coordinates in [-1, 1].
[[nodiscard]] double evaluateCenterMeteringWeight(double horizontalNormalized, double verticalNormalized) noexcept;

// Evaluates Simpson quadrature of first-derivative-continuous Tukey peripheral + center-weighted
// angular metering sensitivity over [startAngleRadians, endAngleRadians].
[[nodiscard]] double integrateAngularMeteringWeight(double horizontalNormalized, double startAngleRadians,
                                                    double endAngleRadians,
                                                    double maximumVerticalAngleRadians) noexcept;

// Intersects a vertical angular band with the exact analytic planet ground arc on the unit circle.
[[nodiscard]] bool intersectVerticalBandWithGroundArc(double bandStartAngleRadians, double bandEndAngleRadians,
                                                      double nadirCenterAngleRadians, double groundHalfArcAngleRadians,
                                                      double& groundStartAngleOut, double& groundEndAngleOut) noexcept;

// Intersects a ray with an origin-centered sphere and writes the nearest positive hit distance.
[[nodiscard]] bool intersectOriginCenteredSphere(const glm::dvec3& rayOrigin, const glm::dvec3& rayDirectionUnit,
                                                 double sphereRadius, double& hitDistanceOut) noexcept;

// Evaluates CIE Rec. 709 linear red-green-blue emission matching PhysicalBlackbodyCommon.slang (Planck 1901;
// Wyman, Sloan & Shirley 2013 16-bin CIE 1931 quadrature normalized to 1.78 at 1,800 kelvin).
[[nodiscard]] glm::vec3 computePhysicalBlackbodyLinearColor(double temperatureKelvin) noexcept;

// Evaluates CIE Rec. 709 linear luminance matching PhysicalBlackbodyCommon.slang (Planck 1901;
// Wyman, Sloan & Shirley 2013 16-bin CIE 1931 quadrature normalized to 1.78 at 1,800 kelvin).
[[nodiscard]] double computePhysicalBlackbodyLinearLuminance(double temperatureKelvin) noexcept;

// Computes a smooth, strictly monotonic photographic camera exposure scale before AgX display mapping
// (ISO 2720:1974; Reinhard et al. 2002; Lagarde & de Rousiers 2014). Remains identically at
// nominalCameraExposureScale for cold vacuum/thin-sky or night scenes, adapts up to maximumExposureScale under
// sunlit optically-thick overcast atmospheres, and stops down smoothly on incandescent magma.
[[nodiscard]] float computePhysicalAutoExposureScale(double meteredLinearLuminance,
                                                     float maximumExposureScale = nominalCameraExposureScale) noexcept;

// Advances smooth exponential eye adaptation in base-2 logarithmic exposure space (Lagarde & de Rousiers 2014).
// Snaps directly to targetExposureScale on first frame, planetary revision change, daylight toggle, camera
// teleport exceeding cameraExposureTeleportSnapDistanceMeters, or non-positive/discontinuous frame deltas.
[[nodiscard]] float advanceAdaptedCameraExposureScale(
    CameraExposureAdaptationState& state, float targetExposureScale, double frameDeltaSeconds,
    std::uint64_t sourceRunIdentity, std::uint64_t sourceMatterRevision, const glm::dvec3& observerWorldPositionMeters,
    bool daylightEnabled, double adaptationTimeConstantSeconds = defaultCameraExposureAdaptationTimeConstantSeconds,
    float maximumExposureScale = nominalCameraExposureScale) noexcept;

// Integrates center-weighted linear luminance across a deterministic 9 x 7 normalized viewport grid.
template <typename EvaluateSampleLuminance>
[[nodiscard]] float meterCenterWeightedViewportExposure(
    const EvaluateSampleLuminance& evaluateSampleLuminance) noexcept {
    constexpr int horizontalSampleCount = 9;
    constexpr int verticalSampleCount = 7;
    double weightedLuminanceSum = 0.0;
    double totalWeight = 0.0;
    for (int verticalIndex = 0; verticalIndex < verticalSampleCount; ++verticalIndex) {
        const double verticalNormalized =
            -0.85 + 1.70 * (static_cast<double>(verticalIndex) / static_cast<double>(verticalSampleCount - 1));
        for (int horizontalIndex = 0; horizontalIndex < horizontalSampleCount; ++horizontalIndex) {
            const double horizontalNormalized =
                -0.85 + 1.70 * (static_cast<double>(horizontalIndex) / static_cast<double>(horizontalSampleCount - 1));
            const double sampleWeight = evaluateCenterMeteringWeight(horizontalNormalized, verticalNormalized);
            weightedLuminanceSum += sampleWeight * evaluateSampleLuminance(horizontalNormalized, verticalNormalized);
            totalWeight += sampleWeight;
        }
    }
    const double meteredLinearLuminance = totalWeight > 0.0 ? (weightedLuminanceSum / totalWeight) : 0.0;
    return computePhysicalAutoExposureScale(meteredLinearLuminance);
}

} // namespace derivean::render::world
