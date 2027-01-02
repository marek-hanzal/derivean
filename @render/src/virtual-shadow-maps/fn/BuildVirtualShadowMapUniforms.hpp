#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::virtualShadowMaps {

// Persistent cache-epoch state committed strictly after GPU command buffer submission succeeds.
struct VirtualShadowCacheEpochState {
    bool initialized = false;
    std::uint32_t activeLightSelector = virtualShadowLightSelectorNone;
    glm::vec3 cachedLightDirectionUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 cachedLightRightUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 cachedLightUpUnit{0.0f, 0.0f, 1.0f};
    float cacheEpochOriginLightDepthMeters = 0.0f;
    std::uint32_t frameCounter = 0U;
    world::SurfaceFrameIdentity activeFrameIdentity{};
};

struct VirtualShadowLightSelection {
    std::uint32_t selector = virtualShadowLightSelectorNone;
    glm::vec3 directionUnit{0.0f, 1.0f, 0.0f};
    float horizonElevationFade = 0.0f;
};

[[nodiscard]] inline float evaluateSmoothstepUnit(float edgeLower, float edgeUpper, float value) noexcept {
    const float span = std::max(edgeUpper - edgeLower, 1.0e-6f);
    const float normalized = std::clamp((value - edgeLower) / span, 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

[[nodiscard]] inline VirtualShadowLightSelection resolveVirtualShadowActiveLight(
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const glm::vec3 observerFromCenter(surfaceUniforms.localObserverAndSolarRadiusRadians);
    const float observerRadiusMeters = std::max(glm::length(observerFromCenter), 1.0f);
    const glm::vec3 observerRadialUpUnit = observerFromCenter / observerRadiusMeters;
    const glm::vec3 observerPlanetCentered = observerFromCenter / planetRadiusMeters;

    glm::vec3 sunDirectionRaw(surfaceUniforms.localSunAndCellsPerSide);
    if (surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0f) {
        sunDirectionRaw = glm::vec3(surfaceUniforms.localEclipseGeometry.sunCenterAndRadius) - observerPlanetCentered;
    }
    const float sunDirectionLength = glm::length(sunDirectionRaw);
    const float solarIrradianceScale = surfaceUniforms.solarIrradianceAndLightingOptions.x;
    if (solarIrradianceScale > 1.0e-5f && sunDirectionLength > 1.0e-5f) {
        const glm::vec3 sunDirectionUnit = sunDirectionRaw / sunDirectionLength;
        const float sunElevationSine = glm::dot(observerRadialUpUnit, sunDirectionUnit);
        if (sunElevationSine > 0.01f) {
            return VirtualShadowLightSelection{
                .selector = virtualShadowLightSelectorSun,
                .directionUnit = sunDirectionUnit,
                .horizonElevationFade = evaluateSmoothstepUnit(0.01f, 0.045f, sunElevationSine),
            };
        }
    }

    const glm::vec3 moonDirectionRaw(surfaceUniforms.localMoonDirectionAndIrradianceScale);
    const float moonDirectionLength = glm::length(moonDirectionRaw);
    const float lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    if (lunarIrradianceScale > 1.0e-5f && moonDirectionLength > 1.0e-5f) {
        const glm::vec3 moonDirectionUnit = moonDirectionRaw / moonDirectionLength;
        const float moonElevationSine = glm::dot(observerRadialUpUnit, moonDirectionUnit);
        if (moonElevationSine > 0.02f) {
            return VirtualShadowLightSelection{
                .selector = virtualShadowLightSelectorMoon,
                .directionUnit = moonDirectionUnit,
                .horizonElevationFade = evaluateSmoothstepUnit(0.02f, 0.06f, moonElevationSine),
            };
        }
    }

    return VirtualShadowLightSelection{};
}

inline void buildOrthonormalLightBasis(const glm::vec3& lightDirectionUnit, glm::vec3& lightRightUnitOut,
                                       glm::vec3& lightUpUnitOut) noexcept {
    const glm::vec3 referenceAxis =
        (std::abs(lightDirectionUnit.y) < 0.98f) ? glm::vec3{0.0f, 1.0f, 0.0f} : glm::vec3{0.0f, 0.0f, 1.0f};
    lightRightUnitOut = glm::normalize(glm::cross(referenceAxis, lightDirectionUnit));
    lightUpUnitOut = glm::normalize(glm::cross(lightDirectionUnit, lightRightUnitOut));
}

struct VirtualShadowUniformBuildResult {
    VirtualShadowMapUniforms uniforms{};
    VirtualShadowCacheEpochState nextEpochState{};
    bool active = false;
    bool triggeredFullInvalidation = false;
    std::uint32_t consumedInvalidationRegionCount = 0U;
};

[[nodiscard]] inline VirtualShadowUniformBuildResult buildVirtualShadowMapUniforms(
    const VirtualShadowCacheEpochState& currentEpochState, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::SurfaceFrameIdentity& currentFrameIdentity, bool allowProgressiveStreaming, bool forceFullInvalidation,
    std::span<const VirtualShadowInvalidationRegion> pendingInvalidationRegions) noexcept {
    VirtualShadowUniformBuildResult result{};
    result.nextEpochState = currentEpochState;

    const VirtualShadowLightSelection lightSelection = resolveVirtualShadowActiveLight(surfaceUniforms);
    if (lightSelection.selector == virtualShadowLightSelectorNone) {
        result.active = false;
        result.uniforms.lightDirectionAndActiveSelector = {0.0f, 1.0f, 0.0f, 0.0f};
        return result;
    }

    const glm::vec3 observerAnchorMeters(surfaceUniforms.eyeMetersAndRadius);
    const float angularInvalidationCosine = std::cos(virtualShadowLightAngularInvalidationRadians);
    const bool frameChanged = !currentEpochState.initialized ||
                              !currentEpochState.activeFrameIdentity.matchesSolidSurface(currentFrameIdentity);
    const bool lightSwitched = currentEpochState.activeLightSelector != lightSelection.selector;
    const bool lightRotatedBeyondThreshold =
        !currentEpochState.initialized ||
        glm::dot(lightSelection.directionUnit, currentEpochState.cachedLightDirectionUnit) < angularInvalidationCosine;
    const float observerLightDepthAgainstCached =
        glm::dot(observerAnchorMeters, -currentEpochState.cachedLightDirectionUnit);
    const bool epochDepthDrifted =
        currentEpochState.initialized &&
        std::abs(observerLightDepthAgainstCached - currentEpochState.cacheEpochOriginLightDepthMeters) >
            virtualShadowEpochDepthDriftInvalidationMeters;

    const bool fullInvalidate =
        forceFullInvalidation || frameChanged || lightSwitched || lightRotatedBeyondThreshold || epochDepthDrifted;

    VirtualShadowCacheEpochState nextEpoch = currentEpochState;
    if (fullInvalidate) {
        nextEpoch.initialized = true;
        nextEpoch.activeLightSelector = lightSelection.selector;
        nextEpoch.cachedLightDirectionUnit = lightSelection.directionUnit;
        buildOrthonormalLightBasis(nextEpoch.cachedLightDirectionUnit, nextEpoch.cachedLightRightUnit,
                                   nextEpoch.cachedLightUpUnit);
        nextEpoch.cacheEpochOriginLightDepthMeters =
            glm::dot(observerAnchorMeters, -nextEpoch.cachedLightDirectionUnit);
        nextEpoch.activeFrameIdentity = currentFrameIdentity;
    }
    nextEpoch.frameCounter = std::max(currentEpochState.frameCounter + 1U, 1U);

    const float observerLightEastMeters = glm::dot(observerAnchorMeters, nextEpoch.cachedLightRightUnit);
    const float observerLightNorthMeters = glm::dot(observerAnchorMeters, nextEpoch.cachedLightUpUnit);
    const std::int32_t halfWindowPages = static_cast<std::int32_t>(virtualShadowPagesPerClipmapSide / 2U);

    VirtualShadowMapUniforms uniforms{};
    uniforms.lightDirectionAndActiveSelector = {nextEpoch.cachedLightDirectionUnit,
                                                static_cast<float>(lightSelection.selector)};
    uniforms.lightRightAndLevelZeroTexelMeters = {nextEpoch.cachedLightRightUnit,
                                                  virtualShadowLevelZeroTexelSizeMeters};
    uniforms.lightUpAndEpochOriginLightDepth = {nextEpoch.cachedLightUpUnit,
                                                nextEpoch.cacheEpochOriginLightDepthMeters};
    uniforms.observerAnchorAndFadeStartMeters = {observerAnchorMeters, virtualShadowFarHorizonFadeStartMeters};
    uniforms.sunElevationFadeAndFadeEndMeters = {
        lightSelection.horizonElevationFade,
        1.0f / static_cast<float>(virtualShadowPhysicalAtlasResolutionTexels),
        virtualShadowLevelZeroPageSizeMeters,
        virtualShadowFarHorizonFadeEndMeters,
    };

    for (std::uint32_t level = 0U; level < virtualShadowClipmapLevelCount; ++level) {
        const float scaleMultiplier = std::ldexp(1.0f, static_cast<int>(level));
        const float pageWorldSizeMeters = virtualShadowLevelZeroPageSizeMeters * scaleMultiplier;
        const float texelWorldSizeMeters = virtualShadowLevelZeroTexelSizeMeters * scaleMultiplier;
        const auto centerPageX = static_cast<std::int32_t>(std::floor(observerLightEastMeters / pageWorldSizeMeters));
        const auto centerPageY = static_cast<std::int32_t>(std::floor(observerLightNorthMeters / pageWorldSizeMeters));
        uniforms.clipmapMinimumPageAndReserved[level] = {centerPageX - halfWindowPages, centerPageY - halfWindowPages,
                                                         0, 0};

        // Generous epoch-locked depth span preserves millimeter D32_FLOAT precision while keeping cached pages stable.
        const float depthHalfSpanMeters = std::max(16000.0f, pageWorldSizeMeters * 8.0f);
        const float minimumLightDepthMeters = nextEpoch.cacheEpochOriginLightDepthMeters - depthHalfSpanMeters;
        const float inverseDepthSpanMeters = 1.0f / (2.0f * depthHalfSpanMeters);
        uniforms.clipmapLevelMetrics[level] = {pageWorldSizeMeters, texelWorldSizeMeters, minimumLightDepthMeters,
                                               inverseDepthSpanMeters};
    }

    const std::uint32_t dirtyPageBudget =
        allowProgressiveStreaming ? virtualShadowProgressiveDirtyPageBudget : virtualShadowMaximumDirtyPagesPerFrame;
    std::uint32_t regionCount = 0U;
    if (!fullInvalidate) {
        regionCount = static_cast<std::uint32_t>(
            std::min<std::size_t>(pendingInvalidationRegions.size(), virtualShadowMaximumInvalidationRegions));
        for (std::uint32_t regionIndex = 0U; regionIndex < regionCount; ++regionIndex) {
            const VirtualShadowInvalidationRegion& region = pendingInvalidationRegions[regionIndex];
            const float centerLightEast = glm::dot(region.centerAnchorMeters, nextEpoch.cachedLightRightUnit);
            const float centerLightNorth = glm::dot(region.centerAnchorMeters, nextEpoch.cachedLightUpUnit);
            uniforms.invalidationLightSpheres[regionIndex] = {centerLightEast, centerLightNorth,
                                                              std::max(region.radiusMeters, 1.0f), 0.0f};
        }
    } else {
        regionCount = static_cast<std::uint32_t>(pendingInvalidationRegions.size());
    }

    uniforms.frameAndBudgetParameters = {
        nextEpoch.frameCounter,
        dirtyPageBudget,
        fullInvalidate ? 1U : 0U,
        fullInvalidate ? 0U : regionCount,
    };

    result.uniforms = uniforms;
    result.nextEpochState = nextEpoch;
    result.active = true;
    result.triggeredFullInvalidation = fullInvalidate;
    result.consumedInvalidationRegionCount = regionCount;
    return result;
}

} // namespace derivean::render::virtualShadowMaps
