#pragma once

#include "temporal-antialiasing/constant/TemporalAntialiasingSettings.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingCameraHistory.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/mat3x3.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::temporalAntialiasing {

// Exact Van der Corput radical inverse in integer base (Halton 1960; docs/credits.md).
[[nodiscard]] constexpr float evaluateHaltonSequenceValue(std::uint32_t sampleIndex, std::uint32_t radixBase) noexcept {
    float result = 0.0f;
    float fractionalWeight = 1.0f / static_cast<float>(radixBase);
    std::uint32_t remaining = sampleIndex;
    while (remaining > 0U) {
        result += fractionalWeight * static_cast<float>(remaining % radixBase);
        remaining /= radixBase;
        fractionalWeight /= static_cast<float>(radixBase);
    }
    return result;
}

// Deterministic 16-phase Halton(2, 3) sub-pixel offset in [-0.5, +0.5]^2 viewport pixels.
// Frame 0 (history reset) uses exact (0.0, 0.0) so cuts, teleports, and 1-frame snapshots never shift sub-pixel
// centers; accumulated frames 1..16 cycle cleanly through Halton indices 1..16.
[[nodiscard]] constexpr glm::vec2 computeHaltonSubPixelJitterPixels(std::uint32_t haltonPhaseIndex,
                                                                    bool isHistoryResetFrame) noexcept {
    if (isHistoryResetFrame) {
        return glm::vec2{0.0f, 0.0f};
    }
    const std::uint32_t sequenceIndex = 1U + (haltonPhaseIndex % temporalAntialiasingHaltonPhaseCount);
    return glm::vec2{
        evaluateHaltonSequenceValue(sequenceIndex, 2U) - 0.5f,
        evaluateHaltonSequenceValue(sequenceIndex, 3U) - 0.5f,
    };
}

// Converts viewport pixel jitter (+X right, +Y down) into normalized device coordinate shift (+X right, +Y up).
[[nodiscard]] inline glm::vec2 convertPixelJitterToNormalizedDevice(glm::vec2 jitterPixels,
                                                                    std::uint32_t viewportWidthPixels,
                                                                    std::uint32_t viewportHeightPixels) noexcept {
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U) {
        return glm::vec2{0.0f, 0.0f};
    }
    return glm::vec2{
        (2.0f * jitterPixels.x) / static_cast<float>(viewportWidthPixels),
        (-2.0f * jitterPixels.y) / static_cast<float>(viewportHeightPixels),
    };
}

// Applies sub-pixel NDC translation to any clip-space view-projection matrix without altering clip.z or clip.w.
[[nodiscard]] inline glm::mat4 applySubPixelJitterToViewProjection(const glm::mat4& unjitteredViewProjection,
                                                                   glm::vec2 jitterNormalizedDevice) noexcept {
    if (jitterNormalizedDevice.x == 0.0f && jitterNormalizedDevice.y == 0.0f) {
        return unjitteredViewProjection;
    }
    glm::mat4 jitterTransform(1.0f);
    jitterTransform[3][0] = jitterNormalizedDevice.x;
    jitterTransform[3][1] = jitterNormalizedDevice.y;
    return jitterTransform * unjitteredViewProjection;
}

[[nodiscard]] inline glm::dmat3 buildChartToWorldBasisMatrix(
    const TemporalAntialiasingCameraSnapshot& snapshot) noexcept {
    return glm::dmat3{snapshot.chartEastAxis, snapshot.chartUpAxis, snapshot.chartSouthAxis};
}

[[nodiscard]] inline glm::dvec3 computePlanetCenteredWorldEyeMeters(
    const TemporalAntialiasingCameraSnapshot& snapshot) noexcept {
    const glm::dvec3 eyeFromPlanetCenterInChart =
        snapshot.eyeProjectedChartMeters + glm::dvec3{0.0, snapshot.planetRadiusMeters, 0.0};
    return buildChartToWorldBasisMatrix(snapshot) * eyeFromPlanetCenterInChart;
}

[[nodiscard]] inline bool viewportsMatch(const std::optional<SDL_Rect>& first,
                                         const std::optional<SDL_Rect>& second) noexcept {
    if (first.has_value() != second.has_value()) {
        return false;
    }
    if (!first.has_value()) {
        return true;
    }
    return first->x == second->x && first->y == second->y && first->w == second->w && first->h == second->h;
}

// Determines whether temporal history must reset cleanly on Frame 0, resize, viewport change, planet switch,
// FOV/aspect change, instant camera cut, or teleport — while explicitly PRESERVING history across smooth flight
// local tangent chart re-anchoring!
[[nodiscard]] inline bool shouldResetTemporalHistory(const TemporalAntialiasingCameraSnapshot& previous,
                                                     const TemporalAntialiasingCameraSnapshot& current) noexcept {
    if (!previous.valid || !current.valid) {
        return true;
    }
    if (previous.targetWidthPixels != current.targetWidthPixels ||
        previous.targetHeightPixels != current.targetHeightPixels ||
        !viewportsMatch(previous.viewport, current.viewport)) {
        return true;
    }
    if (previous.planetSeed != current.planetSeed || previous.sourceRunIdentity != current.sourceRunIdentity ||
        previous.sourceMatterRevision != current.sourceMatterRevision ||
        previous.reliefBaseRevision != current.reliefBaseRevision ||
        previous.landingGeneration != current.landingGeneration ||
        previous.flashlightModeCode != current.flashlightModeCode ||
        std::abs(previous.surfaceAtmosphericPressureScale - current.surfaceAtmosphericPressureScale) > 1.0e-3f ||
        std::abs(previous.planetRadiusMeters - current.planetRadiusMeters) > 1.0e-3) {
        return true;
    }
    const double sunAlignment = glm::dot(previous.sunDirectionWorldUnit, current.sunDirectionWorldUnit);
    if (!std::isfinite(sunAlignment) || sunAlignment < 0.995) {
        return true;
    }
    if (std::abs(static_cast<double>(previous.verticalFieldOfViewRadians) -
                 static_cast<double>(current.verticalFieldOfViewRadians)) >
            temporalAntialiasingProjectionParameterTolerance ||
        std::abs(static_cast<double>(previous.aspectRatio) - static_cast<double>(current.aspectRatio)) >
            temporalAntialiasingProjectionParameterTolerance) {
        return true;
    }

    const bool sameChartBasis = previous.chartEastAxis == current.chartEastAxis &&
                                previous.chartUpAxis == current.chartUpAxis &&
                                previous.chartSouthAxis == current.chartSouthAxis;
    const double eyeJumpMeters =
        sameChartBasis
            ? glm::length(current.eyeProjectedChartMeters - previous.eyeProjectedChartMeters)
            : glm::length(computePlanetCenteredWorldEyeMeters(current) - computePlanetCenteredWorldEyeMeters(previous));
    if (!std::isfinite(eyeJumpMeters) || eyeJumpMeters > temporalAntialiasingTeleportResetDistanceMeters) {
        return true;
    }

    const glm::dvec3 previousWorldLook =
        glm::normalize(buildChartToWorldBasisMatrix(previous) * previous.cameraLookUnit);
    const glm::dvec3 currentWorldLook = glm::normalize(buildChartToWorldBasisMatrix(current) * current.cameraLookUnit);
    const double lookAlignment = glm::dot(previousWorldLook, currentWorldLook);
    return !std::isfinite(lookAlignment) || lookAlignment < temporalAntialiasingMinimumContinuousLookDotProduct;
}

// Constructs the exact double-precision matrix mapping current eye-relative chart coordinates (w=1 for finite surface
// points, w=0 for sky directions at infinity) into previous frame UNJITTERED clip space.
// Fast-paths exact identity rotation when on the same chart (zero planetary-radius cancellation) and computes
// sub-nanometer double-precision relative rotation + eye translation across local tangent chart re-anchoring.
[[nodiscard]] inline glm::mat4 buildPreviousUnjitteredViewProjectionInCurrentChart(
    const TemporalAntialiasingCameraSnapshot& previous, const TemporalAntialiasingCameraSnapshot& current) noexcept {
    const double focalLength = 1.0 / std::tan(0.5 * static_cast<double>(previous.verticalFieldOfViewRadians));
    const double safeAspectRatio = std::max(static_cast<double>(previous.aspectRatio), 0.1);
    const double nearMeters = static_cast<double>(previous.nearPlaneMeters);
    const double farMeters = static_cast<double>(previous.farPlaneMeters);
    const double rangeDivisor = std::max(farMeters - nearMeters, 1.0e-3);

    glm::dmat4 previousProjection(0.0);
    previousProjection[0][0] = focalLength / safeAspectRatio;
    previousProjection[1][1] = focalLength;
    previousProjection[2][2] = nearMeters / rangeDivisor;
    previousProjection[2][3] = -1.0;
    previousProjection[3][2] = (farMeters * nearMeters) / rangeDivisor;

    const glm::dmat4 previousView =
        glm::lookAt(glm::dvec3{0.0, 0.0, 0.0}, previous.cameraLookUnit, previous.cameraViewUpUnit);

    const bool sameChartBasis = previous.chartEastAxis == current.chartEastAxis &&
                                previous.chartUpAxis == current.chartUpAxis &&
                                previous.chartSouthAxis == current.chartSouthAxis;
    glm::dmat3 currentToPreviousRotation(1.0);
    glm::dvec3 eyeDeltaInPreviousChart{0.0, 0.0, 0.0};
    if (sameChartBasis) {
        eyeDeltaInPreviousChart = current.eyeProjectedChartMeters - previous.eyeProjectedChartMeters;
    } else {
        const glm::dmat3 previousChartToWorld = buildChartToWorldBasisMatrix(previous);
        const glm::dmat3 currentChartToWorld = buildChartToWorldBasisMatrix(current);
        const glm::dmat3 worldToPreviousChart = glm::transpose(previousChartToWorld);
        currentToPreviousRotation = worldToPreviousChart * currentChartToWorld;
        const glm::dvec3 eyeDeltaWorld =
            computePlanetCenteredWorldEyeMeters(current) - computePlanetCenteredWorldEyeMeters(previous);
        eyeDeltaInPreviousChart = worldToPreviousChart * eyeDeltaWorld;
    }

    glm::dmat4 currentToPreviousChart(1.0);
    currentToPreviousChart[0] = glm::dvec4{currentToPreviousRotation[0], 0.0};
    currentToPreviousChart[1] = glm::dvec4{currentToPreviousRotation[1], 0.0};
    currentToPreviousChart[2] = glm::dvec4{currentToPreviousRotation[2], 0.0};
    currentToPreviousChart[3] = glm::dvec4{eyeDeltaInPreviousChart, 1.0};

    return glm::mat4(previousProjection * previousView * currentToPreviousChart);
}

} // namespace derivean::render::temporalAntialiasing
