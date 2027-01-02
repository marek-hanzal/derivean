// Cohesion (261 lines): single pure builder packing toroidal advection uniforms, impulse sorting, and scroll deltas.
#pragma once

#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "volumetric-clouds/constant/VolumetricCloudSystemConstants.hpp"
#include "volumetric-clouds/schema/VolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-clouds/schema/VolumetricCloudImpulse.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::volumetricClouds {

struct VolumetricCloudAdvectionTrackingState {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t landingGeneration = 0U;
    glm::vec2 lastOriginChartMeters{0.0f, 0.0f};
    float lastBaseAltitudeMeters = 0.0f;
    glm::vec3 lastObserverChartMeters{0.0f, 0.0f, 0.0f};
    double lastElapsedSeconds = 0.0;
    float accumulatedAdvectionSeconds = 0.0f;
    std::uint32_t stepCounter = 0U;
};

// Builds deterministic toroidal 3D GPU advection step uniforms, assembling synoptic wind, terrain-aware vertical
// framing, automatic player flight-wake vortices, active VolumetricPlume updrafts, and explicit debug/test impulses.
inline void buildVolumetricCloudAdvectionUniforms(
    const world::PlanetSurfacePreparedFrame& preparedFrame, const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricPlumeRenderer* volumetricPlumeRenderer,
    std::span<const VolumetricCloudImpulse> explicitImpulses, VolumetricCloudAdvectionTrackingState& trackingInOut,
    VolumetricCloudAdvectionStepUniforms& stepUniformsOut,
    VolumetricCloudAdvectionSamplingUniforms& samplingUniformsOut) noexcept {
    stepUniformsOut = {};
    samplingUniformsOut = {};

    const world::PlanetSurfaceUniforms& surfaceUniforms = preparedFrame.surfaceUniforms;
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const world::ExtractedCloudDeckParameters cloudDeck =
        world::extractCloudDeckParameters(surfaceUniforms.atmosphericOptics);
    const float cloudCoverage = cloudDeck.coverage;
    const float cloudBaseAltitudeMeters = cloudDeck.baseAltitudeMeters;
    const float cloudThicknessMeters = cloudDeck.thicknessMeters;
    const float cloudPeakExtinctionPerMeter = cloudDeck.peakExtinctionPerMeter;

    // Disable local 3D advection cleanly in vacuum, clear sky, or ultra-thin synthetic optical-depth calibration runs.
    if (atmospherePressureScale <= 0.0f || cloudCoverage <= 1.0e-4f || cloudThicknessMeters <= 1.0f ||
        cloudPeakExtinctionPerMeter < 0.0005f) {
        return;
    }

    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const float observerChartEastMeters = surfaceUniforms.eyeMetersAndRadius.x;
    const float observerChartSouthMeters = surfaceUniforms.eyeMetersAndRadius.z;
    const float observerAltitudeMeters = std::max(surfaceUniforms.chartUpWorldAndReserved.w, 0.0f);
    const glm::vec3 currentObserverChartMeters{observerChartEastMeters, observerAltitudeMeters,
                                               observerChartSouthMeters};

    // Snap horizontal window origin to exact 256 m velocity-voxel multiples for artifact-free toroidal scrolling.
    const float snappedCenterEastMeters =
        std::floor(observerChartEastMeters / volumetricCloudVelocityHorizontalVoxelMeters + 0.5f) *
        volumetricCloudVelocityHorizontalVoxelMeters;
    const float snappedCenterSouthMeters =
        std::floor(observerChartSouthMeters / volumetricCloudVelocityHorizontalVoxelMeters + 0.5f) *
        volumetricCloudVelocityHorizontalVoxelMeters;
    const glm::vec2 currentOriginChartMeters{snappedCenterEastMeters - volumetricCloudGridHalfExtentHorizontalMeters,
                                             snappedCenterSouthMeters - volumetricCloudGridHalfExtentHorizontalMeters};

    // Vertical span covers both low-elevation orographic ridges/valleys and the convective cloud deck top + anvil.
    const float baseAltitudeMeters = std::max(0.0f, std::min(cloudBaseAltitudeMeters - 1200.0f, 200.0f));
    const float topAltitudeMeters = std::max(cloudBaseAltitudeMeters + cloudThicknessMeters + 2200.0f, 6400.0f);
    const float verticalExtentMeters = std::clamp(topAltitudeMeters - baseAltitudeMeters, 4800.0f, 12000.0f);

    const bool identityChanged = !trackingInOut.initialized || trackingInOut.planetSeed != preparedFrame.planetSeed ||
                                 trackingInOut.sourceRunIdentity != preparedFrame.sourceRunIdentity ||
                                 trackingInOut.landingGeneration != preparedFrame.landingGeneration;
    const float originJumpMeters = trackingInOut.initialized
                                       ? glm::length(currentOriginChartMeters - trackingInOut.lastOriginChartMeters)
                                       : 1.0e9f;
    const bool baseAltitudeJumped =
        trackingInOut.initialized && std::abs(baseAltitudeMeters - trackingInOut.lastBaseAltitudeMeters) > 250.0f;
    const bool requiresBootstrap = identityChanged || baseAltitudeJumped ||
                                   originJumpMeters > (0.5f * volumetricCloudGridFullExtentHorizontalMeters);

    double rawDeltaSeconds = 0.016;
    if (trackingInOut.initialized && !requiresBootstrap) {
        const double clockDelta = preparedFrame.displayTimeSeconds - trackingInOut.lastElapsedSeconds;
        if (std::isfinite(clockDelta) && clockDelta > 1.0e-5) {
            rawDeltaSeconds = std::clamp(clockDelta, 1.0e-4, 0.25);
        } else if (!explicitImpulses.empty()) {
            // Deterministic test/debug impulses still advance the fluid cleanly even when display clock is paused.
            rawDeltaSeconds = 0.05;
        } else {
            // Freeze 3D fluid advection cleanly when the planetary clock is paused so temporal sky history stays exact.
            rawDeltaSeconds = 0.0;
        }
    }
    const float stepDeltaSeconds = static_cast<float>(rawDeltaSeconds);

    // Derive synoptic planetary wind continuously from oceanWaveField / Coriolis latitude (zero hardcoded biomes).
    glm::vec3 worldWindDirection{surfaceUniforms.oceanWaveField.dominantWindWorldAndFadeEndMeters.x,
                                 surfaceUniforms.oceanWaveField.dominantWindWorldAndFadeEndMeters.y,
                                 surfaceUniforms.oceanWaveField.dominantWindWorldAndFadeEndMeters.z};
    if (glm::length(worldWindDirection) < 1.0e-3f) {
        worldWindDirection =
            glm::vec3(preparedFrame.chartEastAxis) * 0.92f + glm::vec3(preparedFrame.chartSouthAxis) * 0.39f;
    } else {
        worldWindDirection = glm::normalize(worldWindDirection);
    }
    const float synopticSpeedMetersPerSecond = 14.0f + 10.0f * cloudCoverage;
    const glm::vec3 ambientWindChartMetersPerSecond{
        glm::dot(worldWindDirection, glm::vec3(preparedFrame.chartEastAxis)) * synopticSpeedMetersPerSecond,
        0.0f,
        glm::dot(worldWindDirection, glm::vec3(preparedFrame.chartSouthAxis)) * synopticSpeedMetersPerSecond,
    };

    std::uint32_t impulseCount = 0U;
    const auto pushImpulse = [&](const VolumetricCloudImpulse& impulse) noexcept {
        if (impulseCount >= volumetricCloudMaximumImpulses || impulse.radiusMeters <= 1.0f) {
            return;
        }
        stepUniformsOut.impulseChartPositionAndRadius[impulseCount] = {impulse.chartPositionMeters,
                                                                       impulse.radiusMeters};
        stepUniformsOut.impulseVelocityAndVorticity[impulseCount] = {impulse.velocityMetersPerSecond,
                                                                     impulse.vorticityStrengthPerSecond};
        stepUniformsOut.impulseMoistureAndBuoyancy[impulseCount] = {impulse.moistureDelta,
                                                                    impulse.thermalBuoyancyMetersPerSecond, 0.0f, 0.0f};
        ++impulseCount;
    };

    // 1. Explicit caller / debug / GPU test impulses first (highest priority).
    for (const VolumetricCloudImpulse& explicitImpulse : explicitImpulses) {
        pushImpulse(explicitImpulse);
    }

    // 2. Automatic player flight wake when flying fast near/inside the cloud layer (interactive fly-through immersion).
    if (trackingInOut.initialized && !requiresBootstrap && stepDeltaSeconds > 1.0e-4f) {
        const glm::vec3 observerDisplacement = currentObserverChartMeters - trackingInOut.lastObserverChartMeters;
        const glm::vec3 observerVelocity = observerDisplacement / stepDeltaSeconds;
        const float observerSpeed = glm::length(observerVelocity);
        if (observerSpeed > 6.0f && observerSpeed < 2500.0f && observerAltitudeMeters >= baseAltitudeMeters &&
            observerAltitudeMeters <= topAltitudeMeters) {
            const float wakeRadius = std::clamp(160.0f + observerSpeed * 1.4f, 160.0f, 650.0f);
            const float clampedSpeed = std::min(observerSpeed, 180.0f);
            const glm::vec3 wakeVelocity = glm::normalize(observerVelocity) * (clampedSpeed * 0.65f);
            pushImpulse(VolumetricCloudImpulse{
                .chartPositionMeters =
                    currentObserverChartMeters - glm::normalize(observerVelocity) * (wakeRadius * 0.35f),
                .radiusMeters = wakeRadius,
                .velocityMetersPerSecond = wakeVelocity,
                .vorticityStrengthPerSecond = std::clamp(clampedSpeed * 0.025f, 0.25f, 3.5f),
                .moistureDelta = -0.18f,
                .thermalBuoyancyMetersPerSecond = 0.0f,
            });
        }
    }

    // 3. Active Volcanic/Fissure/Impact VolumetricPlume thermal updrafts punching through the cloud layer.
    if (volumetricPlumeRenderer != nullptr && volumetricPlumeRenderer->uploadedInstanceCount() > 0U) {
        const auto packedWords = volumetricPlumeRenderer->packedInstanceWords();
        constexpr std::size_t stride = world::VolumetricPlumeRenderer::packedWordsPerPlumeInstance;
        const std::size_t plumeCount = packedWords.size() / stride;
        for (std::size_t plumeIndex = 0U; plumeIndex < plumeCount && impulseCount < volumetricCloudMaximumImpulses;
             ++plumeIndex) {
            const glm::vec4 centerAndRadius = packedWords[plumeIndex * stride + 0U];
            const glm::vec4 eastAndHeight = packedWords[plumeIndex * stride + 1U];
            const glm::vec4 thermalParameters = packedWords[plumeIndex * stride + 4U];
            const float thermalFactor =
                std::clamp((std::max(thermalParameters.x, thermalParameters.y) - 400.0f) / 1400.0f, 0.15f, 2.5f);
            const float plumeAltitudeMeters = std::max(
                baseAltitudeMeters + 100.0f, observerAltitudeMeters + centerAndRadius.y + 0.5f * eastAndHeight.w);
            pushImpulse(VolumetricCloudImpulse{
                .chartPositionMeters = {observerChartEastMeters + centerAndRadius.x, plumeAltitudeMeters,
                                        observerChartSouthMeters + centerAndRadius.z},
                .radiusMeters = std::clamp(centerAndRadius.w * 2.5f, 220.0f, 1800.0f),
                .velocityMetersPerSecond = {0.0f, 22.0f * thermalFactor, 0.0f},
                .vorticityStrengthPerSecond = 1.4f * thermalFactor,
                .moistureDelta = 0.45f,
                .thermalBuoyancyMetersPerSecond = 28.0f * thermalFactor,
            });
        }
    }

    const bool clipmapAvailable = surfaceClipmap != nullptr && surfaceClipmap->heightEmissionTexture() != nullptr &&
                                  surfaceClipmap->sampler() != nullptr;
    const float orographicMoistureSupply = std::clamp(
        0.35f + 0.55f * cloudCoverage + 0.25f * surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x, 0.0f, 1.0f);

    stepUniformsOut.gridOriginChartAndVerticalExtentMeters = {
        currentOriginChartMeters.x,
        currentOriginChartMeters.y,
        baseAltitudeMeters,
        verticalExtentMeters,
    };
    stepUniformsOut.previousOriginAndStepDeltaSeconds = {
        requiresBootstrap ? currentOriginChartMeters.x : trackingInOut.lastOriginChartMeters.x,
        requiresBootstrap ? currentOriginChartMeters.y : trackingInOut.lastOriginChartMeters.y,
        requiresBootstrap ? baseAltitudeMeters : trackingInOut.lastBaseAltitudeMeters,
        stepDeltaSeconds,
    };
    stepUniformsOut.ambientWindAndBootstrapFlag = {
        ambientWindChartMetersPerSecond,
        requiresBootstrap ? 1.0f : 0.0f,
    };
    stepUniformsOut.cloudDeckAndMoistureParameters = {
        cloudBaseAltitudeMeters,
        cloudThicknessMeters,
        cloudCoverage,
        orographicMoistureSupply,
    };
    stepUniformsOut.impulseCountClipmapTimeAndRadius = {
        static_cast<float>(impulseCount),
        clipmapAvailable ? 1.0f : 0.0f,
        trackingInOut.accumulatedAdvectionSeconds,
        planetRadiusMeters,
    };
    stepUniformsOut.chartEastWorldAndReserved = {glm::vec3(preparedFrame.chartEastAxis), 0.0f};
    stepUniformsOut.chartUpWorldAndReserved = {glm::vec3(preparedFrame.chartUpAxis), 0.0f};
    stepUniformsOut.chartSouthWorldAndReserved = {glm::vec3(preparedFrame.chartSouthAxis), 0.0f};
    if (clipmapAvailable) {
        stepUniformsOut.surfaceClipmap = surfaceClipmap->uniforms();
    }

    // Update sampling uniforms consumed by sky raymarching, froxel baker, and Beer Shadow Map.
    const float advectionBlendWeight = std::clamp((cloudPeakExtinctionPerMeter - 0.0005f) / 0.0015f, 0.0f, 1.0f);
    samplingUniformsOut.originChartAltitudeAndInverseExtent = {
        currentOriginChartMeters.x,
        currentOriginChartMeters.y,
        baseAltitudeMeters,
        1.0f / volumetricCloudGridFullExtentHorizontalMeters,
    };
    samplingUniformsOut.verticalMetricsAndActiveFlag = {
        1.0f / verticalExtentMeters,
        verticalExtentMeters,
        1.0f,
        advectionBlendWeight,
    };
    samplingUniformsOut.chartEastWorldAndPlanetRadius = {glm::vec3(preparedFrame.chartEastAxis), planetRadiusMeters};
    samplingUniformsOut.chartSouthWorldAndElapsedSeconds = {glm::vec3(preparedFrame.chartSouthAxis),
                                                            trackingInOut.accumulatedAdvectionSeconds};

    trackingInOut.initialized = true;
    trackingInOut.planetSeed = preparedFrame.planetSeed;
    trackingInOut.sourceRunIdentity = preparedFrame.sourceRunIdentity;
    trackingInOut.landingGeneration = preparedFrame.landingGeneration;
    trackingInOut.lastOriginChartMeters = currentOriginChartMeters;
    trackingInOut.lastBaseAltitudeMeters = baseAltitudeMeters;
    trackingInOut.lastObserverChartMeters = currentObserverChartMeters;
    trackingInOut.lastElapsedSeconds = preparedFrame.displayTimeSeconds;
    trackingInOut.accumulatedAdvectionSeconds += stepDeltaSeconds;
    ++trackingInOut.stepCounter;
}

} // namespace derivean::render::volumetricClouds
