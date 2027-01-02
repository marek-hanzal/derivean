#pragma once

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysPassInputs.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysUniforms.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::epipolarGodRays {

[[nodiscard]] inline float evaluateSmoothStepRange(float edgeStart, float edgeEnd, float value) noexcept {
    const float span = edgeEnd - edgeStart;
    if (std::abs(span) <= 1.0e-7f) {
        return value >= edgeEnd ? 1.0f : 0.0f;
    }
    const float normalized = std::clamp((value - edgeStart) / span, 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

// Evaluates physical atmospheric eligibility and exact projective on-screen / off-screen epipolar slice geometry.
// Supports both forward crepuscular shafts (converging toward the Sun) and twilight anticrepuscular shafts (Issue #738,
// converging toward the antisolar vanishing point -sunDirectionUnit across solar elevations [-3.15, +8.05] deg with
// zero-pop C0 continuity at dot(sunDirectionUnit, viewLookUnit) == -0.25). Returns false when light shafts are
// physically inactive (clay mode, airless/vacuum world, deep night, daytime behind-camera view, or degenerate frame).
[[nodiscard]] inline bool tryBuildEpipolarGodRaysUniforms(const EpipolarGodRaysPassInputs& inputs,
                                                          EpipolarGodRaysUniforms& uniformsOut) noexcept {
    uniformsOut = {};
    if (inputs.clayGeometryMode || inputs.cameraFrameUniforms == nullptr || inputs.surfaceUniforms == nullptr) {
        return false;
    }
    const world::PlanetSurfaceUniforms& surface = *inputs.surfaceUniforms;
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame = *inputs.cameraFrameUniforms;
    if (surface.regionalGeometry.w != 0U) {
        return false;
    }

    const float solarIrradianceScale = surface.solarIrradianceAndLightingOptions.x;
    const float atmospherePressureScale = surface.solarIrradianceAndLightingOptions.z;
    if (!(solarIrradianceScale > 1.0e-5f) || !(atmospherePressureScale > 1.0e-5f)) {
        return false;
    }

    const glm::vec3 rayleighOpticalDepth = glm::vec3(surface.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry);
    const glm::vec3 mieOpticalDepth = glm::vec3(surface.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight);
    const float groundFogExtinction = surface.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w;
    const float maximumOpticalDepth =
        std::max({rayleighOpticalDepth.x, rayleighOpticalDepth.y, rayleighOpticalDepth.z, mieOpticalDepth.x,
                  mieOpticalDepth.y, mieOpticalDepth.z, groundFogExtinction * 1000.0f});
    if (!(maximumOpticalDepth > 1.0e-7f)) {
        return false;
    }

    const glm::vec3 rawSunDirection = glm::vec3(surface.localSunAndCellsPerSide);
    const float sunDirectionLength = glm::length(rawSunDirection);
    if (!(sunDirectionLength > 1.0e-5f) || !std::isfinite(sunDirectionLength)) {
        return false;
    }
    const glm::vec3 sunDirectionUnit = rawSunDirection / sunDirectionLength;

    const glm::vec3 observerPosition = glm::vec3(surface.localObserverAndSolarRadiusRadians);
    const float observerRadiusMeters = glm::length(observerPosition);
    const glm::vec3 observerRadialUpUnit =
        observerRadiusMeters > 1.0f ? (observerPosition / observerRadiusMeters) : glm::vec3{0.0f, 1.0f, 0.0f};
    const float sunElevationSine = glm::dot(observerRadialUpUnit, sunDirectionUnit);
    const float minimumActiveSunElevationSine =
        std::min(epipolarSunHorizonFadeStartSine, epipolarAntisolarMinimumSunElevationSine);
    if (sunElevationSine <= minimumActiveSunElevationSine) {
        return false;
    }

    const glm::vec3 viewRightScaled = glm::vec3(cameraFrame.viewRightScaledAndFarPlaneMeters);
    const glm::vec3 viewUpScaled = glm::vec3(cameraFrame.viewUpScaledAndReserved);
    const glm::vec3 jitteredViewLook = glm::vec3(cameraFrame.viewLookAndNearPlaneMeters);
    const float tangentHalfHorizontal = glm::length(viewRightScaled);
    const float tangentHalfVertical = glm::length(viewUpScaled);
    if (!(tangentHalfHorizontal > 1.0e-5f) || !(tangentHalfVertical > 1.0e-5f)) {
        return false;
    }
    const glm::vec3 viewRightUnit = viewRightScaled / tangentHalfHorizontal;
    const glm::vec3 viewUpUnit = viewUpScaled / tangentHalfVertical;
    const glm::vec3 rawViewLookUnit = glm::cross(viewUpUnit, viewRightUnit);
    const float viewLookLength = glm::length(rawViewLookUnit);
    if (!(viewLookLength > 1.0e-5f)) {
        return false;
    }
    const glm::vec3 viewLookUnit = rawViewLookUnit / viewLookLength;

    const float sunForwardCosine = glm::dot(sunDirectionUnit, viewLookUnit);
    const bool isAntisolarMode = (sunForwardCosine <= epipolarBehindCameraCosineCutoff);
    if (isAntisolarMode) {
        if (sunElevationSine <= epipolarAntisolarMinimumSunElevationSine ||
            sunElevationSine >= epipolarAntisolarMaximumSunElevationSine) {
            return false;
        }
    } else if (sunElevationSine <= epipolarSunHorizonFadeStartSine) {
        return false;
    }

    // Forward crepuscular rays converge toward +sunDirectionUnit; twilight anticrepuscular rays converge in perspective
    // toward the antisolar vanishing point -sunDirectionUnit lying in front of the observer (Lynch & Livingston 2001).
    const glm::vec3 poleDirectionUnit = isAntisolarMode ? -sunDirectionUnit : sunDirectionUnit;
    const float poleForwardCosine = isAntisolarMode ? -sunForwardCosine : sunForwardCosine;
    const float jitterNormalizedX = -glm::dot(jitteredViewLook, viewRightUnit) / tangentHalfHorizontal;
    const float jitterNormalizedY = -glm::dot(jitteredViewLook, viewUpUnit) / tangentHalfVertical;
    const float poleHorizontalScale =
        glm::dot(poleDirectionUnit, viewRightUnit) / tangentHalfHorizontal + poleForwardCosine * jitterNormalizedX;
    const float poleVerticalScale =
        glm::dot(poleDirectionUnit, viewUpUnit) / tangentHalfVertical + poleForwardCosine * jitterNormalizedY;

    const std::array<bool, 4U> edgeIsExit{{
        (poleForwardCosine - poleVerticalScale) > 1.0e-5f,
        (poleForwardCosine - poleHorizontalScale) > 1.0e-5f,
        (poleForwardCosine + poleVerticalScale) > 1.0e-5f,
        (poleForwardCosine + poleHorizontalScale) > 1.0e-5f,
    }};

    std::uint32_t activeExitEdgeCount = 0U;
    std::uint32_t activeExitEdgeMask = 0U;
    for (std::uint32_t edgeIndex = 0U; edgeIndex < 4U; ++edgeIndex) {
        if (edgeIsExit[edgeIndex]) {
            ++activeExitEdgeCount;
            activeExitEdgeMask |= (1U << edgeIndex);
        }
    }
    if (activeExitEdgeCount == 0U) {
        return false;
    }

    std::uint32_t firstCyclicEdge = 0U;
    if (activeExitEdgeCount < 4U) {
        for (std::uint32_t edgeIndex = 0U; edgeIndex < 4U; ++edgeIndex) {
            if (edgeIsExit[edgeIndex] && !edgeIsExit[(edgeIndex + 3U) & 3U]) {
                firstCyclicEdge = edgeIndex;
                break;
            }
        }
    }

    std::array<std::uint32_t, 4U> exitEdgeOffsets{0U, 0U, 0U, 0U};
    std::array<std::uint32_t, 4U> exitEdgeCounts{0U, 0U, 0U, 0U};
    const std::uint32_t baseSlicesPerEdge = epipolarSliceCount / activeExitEdgeCount;
    std::uint32_t remainderSlices = epipolarSliceCount % activeExitEdgeCount;
    std::uint32_t runningSliceOffset = 0U;
    for (std::uint32_t stepIndex = 0U; stepIndex < activeExitEdgeCount; ++stepIndex) {
        const std::uint32_t edgeIndex = (firstCyclicEdge + stepIndex) & 3U;
        const std::uint32_t sliceCount = baseSlicesPerEdge + (remainderSlices > 0U ? 1U : 0U);
        if (remainderSlices > 0U) {
            --remainderSlices;
        }
        exitEdgeOffsets[edgeIndex] = runningSliceOffset;
        exitEdgeCounts[edgeIndex] = sliceCount;
        runningSliceOffset += sliceCount;
    }

    float compositeIntensityWeight = 0.0f;
    if (isAntisolarMode) {
        const float lowerElevationWeight = evaluateSmoothStepRange(epipolarAntisolarMinimumSunElevationSine,
                                                                   epipolarAntisolarLowerFadeEndSine, sunElevationSine);
        const float upperElevationWeight =
            1.0f - evaluateSmoothStepRange(epipolarAntisolarUpperFadeStartSine,
                                           epipolarAntisolarMaximumSunElevationSine, sunElevationSine);
        const float antisolarFacingWeight = evaluateSmoothStepRange(
            -epipolarBehindCameraCosineCutoff, -epipolarAntisolarBehindCameraFadeEndCosine, -sunForwardCosine);
        compositeIntensityWeight = lowerElevationWeight * upperElevationWeight * antisolarFacingWeight;
    } else {
        const float sunHorizonWeight =
            evaluateSmoothStepRange(epipolarSunHorizonFadeStartSine, epipolarSunHorizonFadeEndSine, sunElevationSine);
        const float behindCameraWeight = evaluateSmoothStepRange(epipolarBehindCameraCosineCutoff,
                                                                 epipolarBehindCameraFadeEndCosine, sunForwardCosine);
        compositeIntensityWeight = sunHorizonWeight * behindCameraWeight;
    }
    if (!(compositeIntensityWeight > 1.0e-5f)) {
        return false;
    }

    std::uint32_t featureFlags = 0U;
    if (inputs.virtualShadowMapActive && inputs.virtualShadowPhysicalAtlasTexture != nullptr &&
        inputs.virtualShadowPageTableBuffer != nullptr && inputs.virtualShadowMapUniforms != nullptr) {
        featureFlags |= epipolarFlagVirtualShadowActive;
    }
    if (inputs.surfaceClipmapActive && inputs.surfaceLightingClipmapHeightTexture != nullptr) {
        featureFlags |= epipolarFlagClipmapActive;
    }
    if (inputs.atmosphereTransmittanceLookupActive && inputs.atmosphereDirectTransmittanceTexture != nullptr) {
        featureFlags |= epipolarFlagTransmittanceLookupActive;
    }
    const bool poleOnScreen = (activeExitEdgeCount == 4U) && (poleForwardCosine > 1.0e-4f);
    if (poleOnScreen) {
        featureFlags |= epipolarFlagWrapSlices;
    }
    if (surface.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z > 1.0e-4f) {
        featureFlags |= epipolarFlagCloudShadowActive;
    }
    if (surface.regionalGeometry.y != 0U) {
        featureFlags |= epipolarFlagSolarEclipseActive;
    }
    if (isAntisolarMode) {
        featureFlags |= epipolarFlagAntisolarMode;
    }

    const glm::vec2 onScreenPoleNormalizedDevice =
        poleOnScreen ? glm::vec2{std::clamp(poleHorizontalScale / poleForwardCosine, -1.0f, 1.0f),
                                 std::clamp(poleVerticalScale / poleForwardCosine, -1.0f, 1.0f)}
                     : glm::vec2{0.0f, 0.0f};
    const float modeMaximumMarchDistanceMeters =
        isAntisolarMode ? epipolarAntisolarMaximumMarchDistanceMeters : epipolarDefaultMaximumMarchDistanceMeters;
    const float maximumMarchDistanceMeters =
        std::min(std::max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 200.0f), modeMaximumMarchDistanceMeters);
    const float shaftScatteringGain =
        isAntisolarMode ? epipolarAntisolarShaftScatteringGain : epipolarDefaultShaftScatteringGain;

    uniformsOut = EpipolarGodRaysUniforms{
        .sunHomogeneousAndWeight = {poleHorizontalScale, poleVerticalScale, poleForwardCosine,
                                    compositeIntensityWeight},
        .sunScreenNormalizedAndParameters = {onScreenPoleNormalizedDevice.x, onScreenPoleNormalizedDevice.y,
                                             maximumMarchDistanceMeters, shaftScatteringGain},
        .exitEdgeSliceOffsets = {exitEdgeOffsets[0U], exitEdgeOffsets[1U], exitEdgeOffsets[2U], exitEdgeOffsets[3U]},
        .exitEdgeSliceCounts = {exitEdgeCounts[0U], exitEdgeCounts[1U], exitEdgeCounts[2U], exitEdgeCounts[3U]},
        .featureFlagsAndReserved = {featureFlags, activeExitEdgeMask, epipolarMaximumRaymarchSteps, 0U},
    };
    return true;
}

} // namespace derivean::render::epipolarGodRays
