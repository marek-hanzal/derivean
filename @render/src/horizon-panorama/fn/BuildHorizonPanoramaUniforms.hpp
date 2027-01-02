#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/schema/HorizonPanoramaCacheState.hpp"
#include "horizon-panorama/schema/HorizonPanoramaUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::horizonPanorama {

struct HorizonPanoramaObserverFrame {
    glm::vec2 observerChartMeters{0.0f, 0.0f};
    glm::vec3 eyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 observerFromCenterMeters{0.0f, 6'371'000.0f, 0.0f};
    glm::vec3 basisEastUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 basisUpUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 basisSouthUnit{0.0f, 0.0f, 1.0f};
    float planetRadiusMeters = 6'371'000.0f;
    float observerAltitudeMeters = 0.0f;
    float minimumElevationRadians = -horizonPanoramaHalfElevationSpanRadians;
    float maximumElevationRadians = horizonPanoramaHalfElevationSpanRadians;
    glm::vec3 sunDirectionUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 moonDirectionUnit{0.0f, 1.0f, 0.0f};
    float solarIrradianceScale = 0.0f;
    float lunarIrradianceScale = 0.0f;
    float atmospherePressureScale = 0.0f;
    float scaleHeightMeters = 8400.0f;
    float lunarEclipseUmbraDepth = 0.0f;
    std::uint32_t solarEclipseActive = 0U;
    glm::vec3 eclipseMoonCenter{0.0f, 0.0f, 0.0f};
    world::AtmosphericOpticalUniforms atmosphericOptics{};
    glm::vec4 ambientMoltenSkinParameters{0.0f, 0.0f, 0.0f, 0.0f};
};

[[nodiscard]] inline glm::vec3 normalizeHorizonDirectionOrDefault(const glm::vec3& vectorValue,
                                                                  const glm::vec3& fallbackUnit) noexcept {
    const float vectorLength = glm::length(vectorValue);
    return vectorLength > 1.0e-5f ? (vectorValue / vectorLength) : fallbackUnit;
}

[[nodiscard]] inline HorizonPanoramaObserverFrame extractHorizonPanoramaObserverFrame(
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    HorizonPanoramaObserverFrame frame{};
    frame.planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    frame.eyeProjectedMeters = glm::vec3(surfaceUniforms.eyeMetersAndRadius);
    frame.observerFromCenterMeters = glm::vec3(surfaceUniforms.localObserverAndSolarRadiusRadians);
    frame.observerChartMeters = {
        surfaceUniforms.chartEastWorldAndReserved.w,
        surfaceUniforms.chartSouthWorldAndReserved.w,
    };

    const float observerRadiusMeters = std::max(glm::length(frame.observerFromCenterMeters), 1.0f);
    frame.observerAltitudeMeters = std::max(0.0f, observerRadiusMeters - frame.planetRadiusMeters);
    frame.basisUpUnit = frame.observerFromCenterMeters / observerRadiusMeters;
    const glm::vec3 rawEast = glm::vec3{1.0f, 0.0f, 0.0f} - frame.basisUpUnit * frame.basisUpUnit.x;
    frame.basisEastUnit = normalizeHorizonDirectionOrDefault(rawEast, {1.0f, 0.0f, 0.0f});
    frame.basisSouthUnit =
        normalizeHorizonDirectionOrDefault(glm::cross(frame.basisEastUnit, frame.basisUpUnit), {0.0f, 0.0f, 1.0f});

    const float radiusRatio = std::clamp(frame.planetRadiusMeters / observerRadiusMeters, 0.0f, 1.0f);
    const float horizonDipRadians = -std::acos(radiusRatio);
    const float clampedCenterElevationRadians = std::clamp(
        horizonDipRadians, horizonPanoramaMinimumClampElevationRadians + horizonPanoramaHalfElevationSpanRadians,
        horizonPanoramaMaximumClampElevationRadians - horizonPanoramaHalfElevationSpanRadians);
    frame.minimumElevationRadians = clampedCenterElevationRadians - horizonPanoramaHalfElevationSpanRadians;
    frame.maximumElevationRadians = clampedCenterElevationRadians + horizonPanoramaHalfElevationSpanRadians;

    frame.sunDirectionUnit =
        normalizeHorizonDirectionOrDefault(glm::vec3(surfaceUniforms.localSunAndCellsPerSide), {0.0f, 1.0f, 0.0f});
    frame.moonDirectionUnit = normalizeHorizonDirectionOrDefault(
        glm::vec3(surfaceUniforms.localMoonDirectionAndIrradianceScale), {0.0f, 1.0f, 0.0f});
    frame.solarIrradianceScale = surfaceUniforms.solarIrradianceAndLightingOptions.x;
    frame.lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    frame.atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    frame.scaleHeightMeters = std::max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1.0f);
    frame.lunarEclipseUmbraDepth = surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w;
    frame.solarEclipseActive = surfaceUniforms.regionalGeometry.y;
    frame.eclipseMoonCenter = glm::vec3(surfaceUniforms.localEclipseGeometry.moonCenterAndRadius);
    frame.atmosphericOptics = surfaceUniforms.atmosphericOptics;
    frame.ambientMoltenSkinParameters = surfaceUniforms.ambientMoltenSkinParameters;
    return frame;
}

[[nodiscard]] inline bool requiresHorizonPanoramaFullRefresh(
    const HorizonPanoramaCacheState& cacheState, const HorizonPanoramaObserverFrame& frame,
    const world::SurfaceFrameIdentity& frameIdentity) noexcept {
    if (!cacheState.initialized || cacheState.pendingFullWarmup) {
        return true;
    }
    if (!cacheState.cachedFrameIdentity.matchesSolidSurface(frameIdentity)) {
        return true;
    }
    if (std::abs(frame.planetRadiusMeters - cacheState.cachedPlanetRadiusMeters) > 1.0f) {
        return true;
    }
    const float horizontalJumpMeters = glm::length(frame.observerChartMeters - cacheState.cachedObserverChartMeters);
    if (horizontalJumpMeters > horizonPanoramaFullRefreshHorizontalJumpMeters) {
        return true;
    }
    if (std::abs(frame.observerAltitudeMeters - cacheState.cachedObserverAltitudeMeters) >
        horizonPanoramaFullRefreshAltitudeJumpMeters) {
        return true;
    }
    if (std::abs(frame.minimumElevationRadians - cacheState.cachedMinimumElevationRadians) >
            horizonPanoramaElevationWindowRebaseToleranceRadians ||
        std::abs(frame.maximumElevationRadians - cacheState.cachedMaximumElevationRadians) >
            horizonPanoramaElevationWindowRebaseToleranceRadians) {
        return true;
    }
    if (glm::dot(frame.sunDirectionUnit, cacheState.cachedSunDirectionUnit) <
        horizonPanoramaFullRefreshSunDotThreshold) {
        return true;
    }
    if (std::abs(frame.atmospherePressureScale - cacheState.cachedAtmospherePressureScale) >
            horizonPanoramaAtmospherePressureTolerance ||
        std::abs(frame.scaleHeightMeters - cacheState.cachedScaleHeightMeters) > 1.0f ||
        frame.solarEclipseActive != cacheState.cachedSolarEclipseActive ||
        std::abs(frame.solarIrradianceScale - cacheState.cachedSolarIrradianceScale) > 1.0e-3f ||
        !(frame.atmosphericOptics == cacheState.cachedAtmosphericOptics) ||
        frame.ambientMoltenSkinParameters != cacheState.cachedAmbientMoltenSkinParameters) {
        return true;
    }
    return false;
}

[[nodiscard]] inline bool requiresHorizonPanoramaAmortizedSweep(const HorizonPanoramaCacheState& cacheState,
                                                                const HorizonPanoramaObserverFrame& frame,
                                                                std::uint32_t dirtyClipmapRingMask) noexcept {
    if ((dirtyClipmapRingMask & horizonPanoramaClipmapOuterRingMask) != 0U) {
        return true;
    }
    if (glm::length(frame.observerChartMeters - cacheState.cachedObserverChartMeters) >
        horizonPanoramaAmortizedHorizontalMoveMeters) {
        return true;
    }
    if (std::abs(frame.observerAltitudeMeters - cacheState.cachedObserverAltitudeMeters) >
        horizonPanoramaAmortizedAltitudeChangeMeters) {
        return true;
    }
    if (glm::dot(frame.sunDirectionUnit, cacheState.cachedSunDirectionUnit) < horizonPanoramaAmortizedSunDotThreshold) {
        return true;
    }
    if (frame.lunarIrradianceScale > 1.0e-5f &&
        (glm::dot(frame.moonDirectionUnit, cacheState.cachedMoonDirectionUnit) <
             horizonPanoramaAmortizedMoonDotThreshold ||
         std::abs(frame.lunarIrradianceScale - cacheState.cachedLunarIrradianceScale) > 1.0e-4f ||
         std::abs(frame.lunarEclipseUmbraDepth - cacheState.cachedLunarEclipseUmbraDepth) > 1.0e-3f)) {
        return true;
    }
    if (frame.solarEclipseActive != 0U &&
        glm::length(frame.eclipseMoonCenter - cacheState.cachedEclipseMoonCenter) > 1.0e-3f) {
        return true;
    }
    return false;
}

[[nodiscard]] inline HorizonPanoramaUpdateUniforms buildHorizonPanoramaUpdateUniforms(
    const HorizonPanoramaCacheState& cacheState, std::uint32_t startColumnIndex, std::uint32_t endColumnIndex,
    const terrainBounce::TerrainBounceSamplingUniforms& terrainBounce = {}) noexcept {
    const float elevationSpanRadians =
        std::max(cacheState.cachedMaximumElevationRadians - cacheState.cachedMinimumElevationRadians, 1.0e-4f);
    return HorizonPanoramaUpdateUniforms{
        .basisEastAndMinimumElevationRadians = {cacheState.cachedBasisEastUnit,
                                                cacheState.cachedMinimumElevationRadians},
        .basisUpAndMaximumElevationRadians = {cacheState.cachedBasisUpUnit, cacheState.cachedMaximumElevationRadians},
        .basisSouthAndInverseElevationSpan = {cacheState.cachedBasisSouthUnit, 1.0f / elevationSpanRadians},
        .observerChartAndDistanceRangeMeters =
            {
                cacheState.cachedObserverChartMeters.x,
                cacheState.cachedObserverChartMeters.y,
                horizonPanoramaInnerMarchStartMeters,
                horizonPanoramaOuterMarchEndMeters,
            },
        .eyeProjectedAndPlanetRadiusMeters = {cacheState.cachedEyeProjectedMeters, cacheState.cachedPlanetRadiusMeters},
        .observerFromCenterAndFadeStartMeters = {cacheState.cachedObserverFromCenterMeters,
                                                 horizonPanoramaOuterFadeStartMeters},
        .sliceColumnRangeAndDimensions =
            {
                startColumnIndex,
                endColumnIndex,
                horizonPanoramaWidthTexels,
                horizonPanoramaHeightTexels,
            },
        .terrainBounce = terrainBounce,
    };
}

[[nodiscard]] inline HorizonPanoramaCompositeUniforms buildHorizonPanoramaCompositeUniforms(
    const HorizonPanoramaCacheState& cacheState, const glm::vec3& cameraLookUnit,
    bool hasLiveVisibilityDepth) noexcept {
    const float elevationSpanRadians =
        std::max(cacheState.cachedMaximumElevationRadians - cacheState.cachedMinimumElevationRadians, 1.0e-4f);
    return HorizonPanoramaCompositeUniforms{
        .basisEastAndMinimumElevationRadians = {cacheState.cachedBasisEastUnit,
                                                cacheState.cachedMinimumElevationRadians},
        .basisUpAndMaximumElevationRadians = {cacheState.cachedBasisUpUnit, cacheState.cachedMaximumElevationRadians},
        .basisSouthAndInverseElevationSpan = {cacheState.cachedBasisSouthUnit, 1.0f / elevationSpanRadians},
        .blendRangeAndFadeMeters =
            {
                horizonPanoramaNearBlendStartMeters,
                horizonPanoramaNearBlendEndMeters,
                horizonPanoramaOuterFadeStartMeters,
                horizonPanoramaOuterMarchEndMeters,
            },
        .cameraLookAndFlags =
            {
                normalizeHorizonDirectionOrDefault(cameraLookUnit, {0.0f, 0.0f, -1.0f}),
                hasLiveVisibilityDepth ? 1.0f : 0.0f,
            },
        .panoramaDimensionsAndReserved = {horizonPanoramaWidthTexels, horizonPanoramaHeightTexels, 0U, 0U},
    };
}

} // namespace derivean::render::horizonPanorama
