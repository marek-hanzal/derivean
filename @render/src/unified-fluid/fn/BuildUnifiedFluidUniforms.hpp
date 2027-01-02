// Cohesion note (439 lines): builds all aligned std140 uniform payloads (Layer A, #724 wavelets, Layer B, Layer C,
// #730 caustics & underwater optics) and authoritative camera underwater submersion state from one unified source.
#pragma once

#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "fluid-continuum/fn/BuildDefaultFluidMaterialCatalog.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/schema/UnifiedFluidNarrowRangeUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidPassInputs.hpp"
#include "unified-fluid/schema/UnifiedFluidSamplingUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidSimulationUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidSubmergedOpticsUniforms.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::unifiedFluid {

struct UnifiedFluidRingPlacementCache {
    std::array<glm::vec2, unifiedFluidShallowWaterRingCount> originsChartMeters{};
    glm::vec2 waveletOriginChartMeters{0.0f, 0.0f};
    bool initialized = false;
};

struct ObserverSubmersionSample {
    float localFluidSurfaceElevationMeters = 0.0f;
    float cameraSubmersionDepthMeters = 0.0f;
    float localTurbidityFraction = 0.0f;
    glm::vec3 absorptionPerMeterRgb{0.340f, 0.0434f, 0.00635f};
    float particulateBackscatterPerMeter = 0.002f;
    bool submergedUnderwater = false;
};

[[nodiscard]] inline glm::vec2 snapChartOriginToCellSpacing(glm::dvec2 centerChartMeters, float cellSpacingMeters,
                                                            std::uint32_t cellsPerSide) noexcept {
    const double safeSpacing = std::max(static_cast<double>(cellSpacingMeters), 0.25);
    const double halfSpanMeters = 0.5 * static_cast<double>(cellsPerSide) * safeSpacing;
    const double snappedWest = std::floor((centerChartMeters.x - halfSpanMeters) / safeSpacing) * safeSpacing;
    const double snappedNorth = std::floor((centerChartMeters.y - halfSpanMeters) / safeSpacing) * safeSpacing;
    return {static_cast<float>(snappedWest), static_cast<float>(snappedNorth)};
}

// Queries authoritative local water surface elevation and optical absorption at the camera's chart coordinate to
// detect true underwater submersion (zero fabricated depth or camera-height cheats).
[[nodiscard]] inline ObserverSubmersionSample evaluateObserverUnderwaterSubmersion(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms,
    const terrain::sparseSdf::ColumnContextClipmapState* clipmapState) noexcept {
    ObserverSubmersionSample result{};
    const glm::dvec3 observerFromCenter = explorerView.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double observerRadiusMeters = glm::length(observerFromCenter);
    if (!(observerRadiusMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return result;
    }
    const double cameraElevationMeters = observerRadiusMeters - planetRadiusMeters;

    bool foundTranslucentWater = false;
    double waterSurfaceElevationMeters = 0.0;
    glm::vec3 sampledAbsorption{0.0f, 0.0f, 0.0f};

    // 1. Primary zero-cost authoritative query from the live Ring 0..N ColumnContextClipmap CPU mirror.
    if (sparseSdfGridUniforms != nullptr && clipmapState != nullptr && !clipmapState->cpuCells.empty()) {
        const std::uint32_t ringSide = std::max(sparseSdfGridUniforms->clipmapDimensionsAndCounts.x, 2U);
        const std::uint32_t ringCount = std::clamp(sparseSdfGridUniforms->clipmapDimensionsAndCounts.y, 1U,
                                                   terrain::sparseSdf::sparseSdfClipmapRingCount);
        const std::uint32_t ringCellStride = ringSide * ringSide;
        const std::uint32_t mask = ringSide - 1U;
        const std::uint32_t startRing =
            std::min((sparseSdfGridUniforms->clipmapDimensionsAndCounts.w >> 8U) & 0xFU, ringCount - 1U);
        const glm::vec2 observerChart{static_cast<float>(explorer.chartMeters.x),
                                      static_cast<float>(explorer.chartMeters.y)};
        for (std::uint32_t ringIndex = startRing; ringIndex < ringCount; ++ringIndex) {
            const glm::vec4 ringDescriptor = sparseSdfGridUniforms->clipmapRingOriginsAndSpacing[ringIndex];
            const glm::vec2 localCoordinate =
                (observerChart - glm::vec2{ringDescriptor.x, ringDescriptor.y}) / std::max(ringDescriptor.z, 0.05f);
            const bool isLastRing = (ringIndex + 1U == ringCount);
            if (!isLastRing && (localCoordinate.x < 1.0f || localCoordinate.y < 1.0f ||
                                localCoordinate.x >= static_cast<float>(ringSide) - 2.0f ||
                                localCoordinate.y >= static_cast<float>(ringSide) - 2.0f)) {
                continue;
            }
            const glm::vec2 clampedLocal =
                glm::clamp(localCoordinate, glm::vec2{0.0f}, glm::vec2{static_cast<float>(ringSide) - 1.001f});
            std::uint32_t packedWrap = 0U;
            std::memcpy(&packedWrap, &ringDescriptor.w, sizeof(packedWrap));
            const std::uint32_t wrapOriginX = packedWrap & 0xFFFFU;
            const std::uint32_t wrapOriginZ = (packedWrap >> 16U) & 0xFFFFU;
            const std::uint32_t wrappedX =
                (static_cast<std::uint32_t>(std::floor(clampedLocal.x)) + wrapOriginX) & mask;
            const std::uint32_t wrappedZ =
                (static_cast<std::uint32_t>(std::floor(clampedLocal.y)) + wrapOriginZ) & mask;
            const std::size_t cellIndex = static_cast<std::size_t>(ringIndex) * ringCellStride +
                                          static_cast<std::size_t>(wrappedZ) * ringSide + wrappedX;
            if (cellIndex < clipmapState->cpuCells.size()) {
                const auto& cell = clipmapState->cpuCells[cellIndex];
                const float fluidPresence =
                    static_cast<float>((cell.packedFluidChannels >> 24U) & 0xFFU) * (1.0f / 255.0f);
                const std::uint32_t columnFlags = (cell.packedMetadata >> 24U) & 0x7FU;
                const bool isMolten = (columnFlags & terrain::sparseSdf::sparseSdfColumnFlagMoltenPlate) != 0U;
                const bool isSeaIce = (columnFlags & terrain::sparseSdf::sparseSdfColumnFlagConsolidatedSeaIce) != 0U;
                const bool hasFluidFlag =
                    (columnFlags & terrain::sparseSdf::sparseSdfColumnFlagHasActiveFluidSurface) != 0U;
                if ((fluidPresence > 0.02f || hasFluidFlag) && !isMolten && !isSeaIce &&
                    cell.waterDepthMeters > 0.02f) {
                    foundTranslucentWater = true;
                    waterSurfaceElevationMeters = static_cast<double>(cell.elevationAndWater.z);
                    sampledAbsorption = glm::vec3{cell.fluidOpticsAndVelocity};
                }
            }
            break;
        }
    }

    // 2. Authoritative SurfaceRelief fallback if clipmap mirror had no wet sample.
    if (!foundTranslucentWater && relief != nullptr) {
        const glm::dvec3 radialUpUnit = observerFromCenter / observerRadiusMeters;
        const glm::dvec3 nadirWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, radialUpUnit);
        std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
            .anchorDistanceMeters = std::hypot(explorer.chartMeters.x, explorer.chartMeters.y),
            .forceAuthoritativeStageB = false,
            .allowNonBlockingVisualFallback = true,
        };
        const engine::surfaceExplorer::SurfaceMaterialSample materialSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, nadirWorldDirection, triangleHint, nullptr,
                                                                 &cascadeOptions, nullptr, false, nullptr, 0.25);
        const auto& ocean = materialSample.oceanSurfaceDecomposition;
        if (ocean.hasWater && !materialSample.hasNearbyMoltenFluid && ocean.effectiveWaterDepthMeters > 0.02) {
            foundTranslucentWater = true;
            waterSurfaceElevationMeters = ocean.waterSurfaceReferenceElevationMeters;
        }
    }

    if (!foundTranslucentWater) {
        return result;
    }

    const double submersionDepthMeters = waterSurfaceElevationMeters - cameraElevationMeters;
    if (submersionDepthMeters <= 0.02) {
        return result;
    }

    result.localFluidSurfaceElevationMeters = static_cast<float>(waterSurfaceElevationMeters);
    result.cameraSubmersionDepthMeters = static_cast<float>(submersionDepthMeters);
    if ((sampledAbsorption.x + sampledAbsorption.y + sampledAbsorption.z) > 1.0e-4f) {
        result.absorptionPerMeterRgb = sampledAbsorption;
    }
    result.localTurbidityFraction = std::clamp((result.absorptionPerMeterRgb.x - 0.34f) * 0.45f, 0.0f, 1.0f);
    result.particulateBackscatterPerMeter = 0.002f + 0.055f * result.localTurbidityFraction;
    result.submergedUnderwater = true;
    return result;
}

[[nodiscard]] inline UnifiedFluidSimulationUniforms buildUnifiedFluidSimulationUniforms(
    const UnifiedFluidSimulationStepInputs& inputs, float stepDeltaSeconds, float elapsedSimulationSeconds,
    std::uint32_t simulationStepIndex, bool resetShallowWater, bool resetWavelets, bool resetParticles,
    bool stepThreeDimensionalParticles, const UnifiedFluidRingPlacementCache& previousPlacement,
    UnifiedFluidRingPlacementCache& updatedPlacementOut) noexcept {
    constexpr std::array<float, unifiedFluidShallowWaterRingCount> ringCellSpacings{
        engine::fluidContinuum::shallowWaterRingZeroCellSpacingMeters,
        engine::fluidContinuum::shallowWaterRingOneCellSpacingMeters,
        engine::fluidContinuum::shallowWaterRingTwoCellSpacingMeters,
    };

    const glm::dvec2 observerChartMeters = inputs.explorer != nullptr ? inputs.explorer->chartMeters : glm::dvec2{0.0};
    const float observerElevationMeters =
        inputs.explorerView != nullptr ? static_cast<float>(inputs.explorerView->eyeMeters.y) : 0.0f;

    UnifiedFluidSimulationUniforms uniforms{};
    for (std::uint32_t ringIndex = 0U; ringIndex < unifiedFluidShallowWaterRingCount; ++ringIndex) {
        const float spacingMeters = ringCellSpacings[ringIndex];
        const glm::vec2 snappedOrigin =
            snapChartOriginToCellSpacing(observerChartMeters, spacingMeters, unifiedFluidShallowWaterRingCellsPerSide);
        updatedPlacementOut.originsChartMeters[ringIndex] = snappedOrigin;
        const bool ringReset = resetShallowWater || !previousPlacement.initialized;
        uniforms.currentRingOriginsSpacingAndReset[ringIndex] = {snappedOrigin.x, snappedOrigin.y, spacingMeters,
                                                                 ringReset ? 1.0f : 0.0f};
        uniforms.previousRingOriginsSpacingAndValid[ringIndex] = {
            previousPlacement.originsChartMeters[ringIndex].x, previousPlacement.originsChartMeters[ringIndex].y,
            spacingMeters, (previousPlacement.initialized && !resetShallowWater) ? 1.0f : 0.0f};
    }

    const float waveletCellSpacingMeters =
        unifiedFluidWaveletDomainSpanMeters / static_cast<float>(unifiedFluidWaveletSpectrumCellsPerSide);
    const glm::vec2 waveletOrigin = snapChartOriginToCellSpacing(observerChartMeters, waveletCellSpacingMeters,
                                                                 unifiedFluidWaveletSpectrumCellsPerSide);
    updatedPlacementOut.waveletOriginChartMeters = waveletOrigin;
    updatedPlacementOut.initialized = true;

    uniforms.timingGravityAndAmbientTemperature = {
        std::clamp(stepDeltaSeconds, 0.0f, 0.05f),
        std::max(elapsedSimulationSeconds, 0.0f),
        static_cast<float>(engine::fluidContinuum::standardSurfaceGravityMetersPerSecondSquared),
        288.15f,
    };

    const float gridHalfSpanHorizontalMeters =
        0.5f * static_cast<float>(unifiedFluidGridDimensionEast) * unifiedFluidGridCellSpacingMeters;
    const float gridHalfSpanVerticalMeters =
        0.5f * static_cast<float>(unifiedFluidGridDimensionUp) * unifiedFluidGridCellSpacingMeters;
    uniforms.particleGridOriginAndSpacingMeters = {
        static_cast<float>(observerChartMeters.x) - gridHalfSpanHorizontalMeters,
        observerElevationMeters - gridHalfSpanVerticalMeters,
        static_cast<float>(observerChartMeters.y) - gridHalfSpanHorizontalMeters,
        unifiedFluidGridCellSpacingMeters,
    };
    uniforms.observerChartAndActiveRadiusMeters = {
        static_cast<float>(observerChartMeters.x),
        observerElevationMeters,
        static_cast<float>(observerChartMeters.y),
        engine::fluidContinuum::localThreeDimensionalActiveRadiusMeters,
    };
    const bool waveletOriginMoved =
        !previousPlacement.initialized ||
        glm::length(waveletOrigin - previousPlacement.waveletOriginChartMeters) > (waveletCellSpacingMeters * 0.5f);
    uniforms.waveletOriginSpanAndReset = {
        waveletOrigin.x,
        waveletOrigin.y,
        unifiedFluidWaveletDomainSpanMeters,
        (resetWavelets || waveletOriginMoved) ? 1.0f : 0.0f,
    };

    // Extract dominant offshore wind/wave forcing direction and significant height from PlanetSurfaceUniforms.
    glm::vec2 offshoreDirection{1.0f, 0.0f};
    float offshoreSignificantWaveHeightMeters = 0.0f;
    float offshorePeakAngularFrequency = 0.85f;
    if (inputs.surfaceUniforms != nullptr) {
        const glm::vec3 worldWind{inputs.surfaceUniforms->oceanWaveField.dominantWindWorldAndFadeEndMeters};
        const glm::vec3 chartEast{inputs.surfaceUniforms->chartEastWorldAndReserved};
        const glm::vec3 chartSouth{inputs.surfaceUniforms->chartSouthWorldAndReserved};
        const glm::vec2 projectedWind{glm::dot(worldWind, chartEast), glm::dot(worldWind, chartSouth)};
        const float windLength = glm::length(projectedWind);
        if (windLength > 1.0e-4f) {
            offshoreDirection = projectedWind / windLength;
        }
        offshoreSignificantWaveHeightMeters =
            std::max(inputs.surfaceUniforms->oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y, 0.0f);
        // Deep-water Pierson-Moskowitz peak period T_p ~= 5.0 * sqrt(H_s) -> omega_p = 2*pi / T_p.
        const float estimatedPeriodSeconds =
            std::clamp(5.0f * std::sqrt(std::max(offshoreSignificantWaveHeightMeters, 0.25f)), 2.5f, 14.0f);
        offshorePeakAngularFrequency = 6.28318530718f / estimatedPeriodSeconds;
    }
    uniforms.offshoreWaveDirectionHeightAndFrequency = {
        offshoreDirection.x,
        offshoreDirection.y,
        offshoreSignificantWaveHeightMeters,
        offshorePeakAngularFrequency,
    };

    const auto defaultCatalog = engine::fluidContinuum::buildDefaultFluidMaterialCatalog();
    const engine::fluidContinuum::FluidMaterialPropertyRow baselineRow =
        inputs.materialOverride.value_or(defaultCatalog.rows[engine::fluidContinuum::diluteAqueousFluidRowIndex]);
    const engine::fluidContinuum::FluidMaterialPropertyRow meltEndpointRow =
        inputs.materialOverride.value_or(defaultCatalog.rows[engine::fluidContinuum::incandescentSilicateMeltRowIndex]);
    uniforms.defaultMaterialRheologyParameters = {
        baselineRow.densityViscosityActivationReference.y,
        baselineRow.yieldTensionRefractiveDispersion.x,
        baselineRow.densityViscosityActivationReference.x,
        baselineRow.yieldTensionRefractiveDispersion.y,
    };
    uniforms.materialOverrideThermalParameters = {
        inputs.materialOverride.has_value() ? 1.0f : 0.0f,
        baselineRow.densityViscosityActivationReference.w,
        baselineRow.thermalPhaseAndCooling.z,
        baselineRow.thermalPhaseAndCooling.x,
    };
    uniforms.materialOverrideArrheniusParameters = {
        baselineRow.densityViscosityActivationReference.z,
        baselineRow.thermalPhaseAndCooling.y,
        baselineRow.densityViscosityActivationReference.w,
        meltEndpointRow.thermalPhaseAndCooling.z,
    };
    uniforms.meltMaterialRheologyParameters = {
        meltEndpointRow.densityViscosityActivationReference.y,
        meltEndpointRow.yieldTensionRefractiveDispersion.x,
        meltEndpointRow.densityViscosityActivationReference.x,
        meltEndpointRow.yieldTensionRefractiveDispersion.y,
    };
    uniforms.meltMaterialThermalAndArrheniusParameters = {
        meltEndpointRow.densityViscosityActivationReference.z,
        meltEndpointRow.thermalPhaseAndCooling.y,
        meltEndpointRow.densityViscosityActivationReference.w,
        meltEndpointRow.thermalPhaseAndCooling.x,
    };

    std::uint32_t featureFlags = 0U;
    if (inputs.enableShallowWaterClipmap) {
        featureFlags |= unifiedFluidFlagShallowWaterActive;
    }
    if (inputs.enableShorelineWavelets) {
        featureFlags |= unifiedFluidFlagShorelineWaveletsActive;
    }
    if (inputs.enableThreeDimensionalParticles) {
        featureFlags |= unifiedFluidFlagThreeDimensionalParticlesActive;
    }
    if (inputs.enableRefractiveCaustics) {
        featureFlags |= unifiedFluidFlagRefractiveCausticsActive;
    }
    if (inputs.enableUnderwaterGodRays) {
        featureFlags |= unifiedFluidFlagUnderwaterGodRaysActive;
    }

    const std::uint32_t injectionCount = static_cast<std::uint32_t>(std::min<std::size_t>(
        inputs.impulseInjections.size(), engine::fluidContinuum::maximumFluidImpulseInjectionsPerStep));
    for (std::uint32_t injectionIndex = 0U; injectionIndex < injectionCount; ++injectionIndex) {
        uniforms.impulseInjections[injectionIndex] = inputs.impulseInjections[injectionIndex];
    }
    std::uint32_t simulationControlBits = 0U;
    if (inputs.sparseSdfBandAActive) {
        simulationControlBits |= (1U << 0U);
    }
    if (resetParticles) {
        simulationControlBits |= (1U << 1U);
    }
    if (stepThreeDimensionalParticles) {
        simulationControlBits |= (1U << 2U);
    }
    if (resetShallowWater) {
        simulationControlBits |= (1U << 3U);
    }
    uniforms.simulationFlagsAndCounts = {
        featureFlags,
        injectionCount,
        simulationControlBits,
        simulationStepIndex,
    };
    return uniforms;
}

[[nodiscard]] inline UnifiedFluidSamplingUniforms buildUnifiedFluidSamplingUniforms(
    const UnifiedFluidSimulationUniforms& simulationUniforms, const ObserverSubmersionSample& submersionSample,
    std::uint32_t activeParticleCount, std::uint32_t simulationStepIndex, bool shallowWaterStepped,
    bool shorelineWaveletsActive) noexcept {
    UnifiedFluidSamplingUniforms sampling{};
    for (std::uint32_t ringIndex = 0U; ringIndex < unifiedFluidShallowWaterRingCount; ++ringIndex) {
        sampling.shallowWaterRingOriginsAndSpacing[ringIndex] = {
            simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex].x,
            simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex].y,
            simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex].z,
            shallowWaterStepped ? 1.0f : 0.0f,
        };
    }
    const float waveletSpanMeters = std::max(simulationUniforms.waveletOriginSpanAndReset.z, 64.0f);
    sampling.shorelineWaveletOriginSpanAndActive = {
        simulationUniforms.waveletOriginSpanAndReset.x,
        simulationUniforms.waveletOriginSpanAndReset.y,
        1.0f / waveletSpanMeters,
        shorelineWaveletsActive ? 1.0f : 0.0f,
    };
    sampling.fluidTimeCycleRefractiveAndDispersion = {
        simulationUniforms.timingGravityAndAmbientTemperature.y,
        2.4f,
        static_cast<float>(engine::fluidContinuum::defaultFluidRefractiveIndex),
        static_cast<float>(engine::fluidContinuum::defaultFluidChromaticDispersionHalfSpread),
    };
    sampling.underwaterCameraState = {
        submersionSample.localFluidSurfaceElevationMeters,
        submersionSample.cameraSubmersionDepthMeters,
        submersionSample.localTurbidityFraction,
        submersionSample.submergedUnderwater ? 1.0f : 0.0f,
    };
    sampling.underwaterAbsorptionAndBackscatter = {
        submersionSample.absorptionPerMeterRgb,
        submersionSample.particulateBackscatterPerMeter,
    };
    sampling.featureFlagsAndParticleCounters = {
        simulationUniforms.simulationFlagsAndCounts.x,
        activeParticleCount,
        simulationStepIndex,
        0U,
    };
    return sampling;
}

[[nodiscard]] inline UnifiedFluidSubmergedOpticsUniforms buildUnifiedFluidSubmergedOpticsUniforms(
    std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels, const std::optional<SDL_Rect>& viewport,
    float nearPlaneMeters, float farPlaneMeters, bool useLinearHdrPipeline, bool enableCaustics,
    const ObserverSubmersionSample& submersionSample) noexcept {
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : backingWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : backingHeightPixels;
    return UnifiedFluidSubmergedOpticsUniforms{
        .viewportOriginAndInverseTargetSize =
            {
                hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f,
                backingWidthPixels > 0U ? (1.0f / static_cast<float>(backingWidthPixels)) : 0.0f,
                backingHeightPixels > 0U ? (1.0f / static_cast<float>(backingHeightPixels)) : 0.0f,
            },
        .projectionNearFarAndFlags =
            {
                nearPlaneMeters,
                farPlaneMeters,
                useLinearHdrPipeline ? 1.0f : 0.0f,
                enableCaustics ? 1.0f : 0.0f,
            },
        .causticOpticsParameters =
            {
                static_cast<float>(engine::fluidContinuum::defaultFluidRefractiveIndex),
                static_cast<float>(engine::fluidContinuum::defaultFluidChromaticDispersionHalfSpread),
                1.0f,
                static_cast<float>(engine::fluidContinuum::referenceSolarAngularDiameterRadians),
            },
        .underwaterMediumParameters =
            {
                submersionSample.localFluidSurfaceElevationMeters,
                submersionSample.cameraSubmersionDepthMeters,
                submersionSample.localTurbidityFraction,
                0.72f,
            },
        .underwaterAbsorptionAndBackscatter =
            {
                submersionSample.absorptionPerMeterRgb,
                submersionSample.particulateBackscatterPerMeter,
            },
        .targetAndViewportDimensions =
            {
                backingWidthPixels,
                backingHeightPixels,
                viewportWidthPixels,
                viewportHeightPixels,
            },
    };
}

} // namespace derivean::render::unifiedFluid
