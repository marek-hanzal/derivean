#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct ChunkMagmaCrustContext {
    double planetRadiusMeters = 6'371'000.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double meltPercolationThreshold = 0.40;
    double elapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    bool enabled = false;
};

[[nodiscard]] inline ChunkMagmaCrustContext makeChunkMagmaCrustContext(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, double radiusMeters) noexcept {
    ChunkMagmaCrustContext context{};
    if (planetary == nullptr) {
        return context;
    }
    context.planetRadiusMeters = radiusMeters > 0.0 ? radiusMeters : planetary->referenceRadiusMeters;
    const auto* localFlow = relief.localFlow.get();
    if (localFlow != nullptr && localFlow->ambientSkinSolidusKelvin > 0.0 &&
        localFlow->ambientSkinLiquidusKelvin > localFlow->ambientSkinSolidusKelvin) {
        context.solidusTemperatureKelvin = localFlow->ambientSkinSolidusKelvin;
        context.liquidusTemperatureKelvin = localFlow->ambientSkinLiquidusKelvin;
        context.meltPercolationThreshold = std::clamp(localFlow->ambientSkinPercolationThreshold, 0.05, 0.95);
    }
    if (localFlow != nullptr && std::isfinite(localFlow->sessionElapsedSeconds) &&
        localFlow->sessionElapsedSeconds > 0.0) {
        context.elapsedSeconds = localFlow->sessionElapsedSeconds;
    }
    // Derive the world-fixed basalt crust seed strictly from persistent planetSeed (never process-local
    // sourceRunIdentity or transient revision), so molten magma-ocean plates freeze in place upon solidification.
    const std::uint64_t planetarySeed = engine::surfaceExplorer::derivePlanetaryBasaltCrustSeed(planetary->planetSeed);
    context.worldCrustSeed =
        (localFlow != nullptr && localFlow->worldCrustSeed != 0U) ? localFlow->worldCrustSeed : planetarySeed;
    context.enabled = planetary->hasAuthoritativeMoltenSurface ||
                      (localFlow != nullptr && !localFlow->useUniformAmbientShaderCooling &&
                       localFlow->ambientSkinSolidusKelvin > 0.0);
    return context;
}

[[nodiscard]] inline bool planetaryHasAnyMoltenSurface(const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                       double /*solidusTemperatureKelvin*/) noexcept {
    return planetary != nullptr && planetary->hasAuthoritativeMoltenSurface;
}

[[nodiscard]] inline std::uint64_t computeStaticChunkMagmaCrustEpoch(float chunkEdgeMeters,
                                                                     double elapsedSeconds) noexcept {
    const double refreshSeconds = chunkEdgeMeters <= 128.0f
                                      ? engine::surfaceExplorer::nearStaticMagmaCrustRefreshSeconds
                                      : engine::surfaceExplorer::farStaticMagmaCrustRefreshSeconds;
    return static_cast<std::uint64_t>(std::floor(std::max(0.0, elapsedSeconds) / refreshSeconds));
}

[[nodiscard]] inline bool applyChunkMagmaCrustToPlanetarySample(const ChunkMagmaCrustContext& context,
                                                                glm::dvec3 surfaceDirectionUnit,
                                                                double filterWidthMeters,
                                                                engine::surfaceExplorer::SurfaceMaterialSample& sample,
                                                                double& elevationMetersInOut) noexcept {
    if (!context.enabled) {
        return false;
    }
    const bool hasSampleMeltingWindow =
        sample.solidusTemperatureKelvin > 0.0f && sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin;
    const double resolvedSolidusKelvin = hasSampleMeltingWindow ? static_cast<double>(sample.solidusTemperatureKelvin)
                                                                : context.solidusTemperatureKelvin;
    const double resolvedLiquidusKelvin = hasSampleMeltingWindow ? static_cast<double>(sample.liquidusTemperatureKelvin)
                                                                 : context.liquidusTemperatureKelvin;
    const double resolvedPercolation =
        (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
            ? static_cast<double>(sample.meltPercolationThreshold)
            : context.meltPercolationThreshold;
    const double resolvedBulkTemperatureKelvin =
        engine::surfaceExplorer::resolveAuthoritativeMoltenBulkTemperatureKelvin(
            static_cast<double>(sample.surfaceTemperatureKelvin), resolvedSolidusKelvin, resolvedLiquidusKelvin,
            static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
            resolvedPercolation);
    if (!engine::surfaceExplorer::canEvaluateMagmaOceanCrust(
            resolvedBulkTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
            static_cast<double>(sample.mobileFluidDepthMeters), sample.hasNearbyMoltenFluid)) {
        return false;
    }
    const engine::surfaceExplorer::MagmaOceanCrustSample crust = engine::surfaceExplorer::evaluateMagmaOceanCrust(
        engine::surfaceExplorer::MagmaOceanCrustQuery{
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = context.planetRadiusMeters,
            .bulkTemperatureKelvin = resolvedBulkTemperatureKelvin,
            .solidusTemperatureKelvin = resolvedSolidusKelvin,
            .liquidusTemperatureKelvin = resolvedLiquidusKelvin,
            .mobileDepthMeters = static_cast<double>(sample.mobileFluidDepthMeters),
            .liquidMassFraction = static_cast<double>(sample.liquidMassFraction),
            .meltPercolationThreshold = resolvedPercolation,
            .elapsedSeconds = context.elapsedSeconds,
            .filterWidthMeters = filterWidthMeters,
            .worldCrustSeed = context.worldCrustSeed,
            .hasNearbyMoltenFluid = sample.hasNearbyMoltenFluid,
        },
        sample.matteAlbedoRgb);
    if (!(crust.crustActivityWeight > 1.0e-5f)) {
        return false;
    }
    elevationMetersInOut += crust.elevationDeltaMeters;
    sample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(elevationMetersInOut);
    sample.surfaceTemperatureKelvin = crust.surfaceTemperatureKelvin;
    sample.matteAlbedoRgb = crust.matteAlbedoRgb;
    sample.stratigraphy.valid = false;
    if (sample.impactCraterOptical.active) {
        sample.impactCraterOptical.overlayBlendWeight = std::clamp(crust.crustActivityWeight, 0.0f, 1.0f);
        sample.impactCraterOptical.overlayAlbedoRgb = crust.matteAlbedoRgb;
    }
    return true;
}

// Samples planetary relief dual-stage, applies horizon-unified magma-ocean crust strictly to pre-bolide molten
// planetary state, and then applies active live bolide craters (so fresh 2,200 K night craters on cold continents
// never trigger basaltic magma-ocean crust darkening).
[[nodiscard]] inline engine::surfaceExplorer::DualStageSurfaceMaterialSample
sampleStaticPlanetaryDualStageWithMagmaCrust(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    std::uint32_t& hintTriangleIndex, engine::surfaceExplorer::PlanetaryCascadeEvaluationMode evaluationMode,
    bool cacheOnlyNonBlocking, bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
    double filterWidthMeters, bool includeDepositedBolideVoxels, bool& appliedAnyMagmaCrustInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr) {
    auto dualSample = engine::surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
        planetary, surfaceDirectionUnit, hintTriangleIndex, evaluationMode, cacheOnlyNonBlocking, nullptr,
        regionalImpactCraters, elevationOnly, singleTriangleRegion, filterWidthMeters);
    const auto syncSecondaryFromPrimary = [&]() noexcept {
        dualSample.secondary = dualSample.primary;
        dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
    };
    const bool hasLiveFlowOverlay = usesReliefOverlay && relief.localFlow && !relief.localFlow->ambientOnly &&
                                    engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow);
    bool appliedLocalFlow = false;
    if (hasLiveFlowOverlay) {
        const auto applyFlowOverlay = [&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample,
                                          double& stageElevationMeters) noexcept -> bool {
            double blendedElevation = stageElevationMeters, flowBlendWeight = 0.0, dynamicWaterDepthMeters = 0.0;
            float blendedTemperature = stageSample.surfaceTemperatureKelvin;
            float breakingFoamFraction = 0.0f, effectiveSeaIceBlend = 0.0f;
            glm::vec3 blendedAlbedo = stageSample.matteAlbedoRgb, flowPatchAlbedo{0.0f};
            if (!engine::surfaceExplorer::sampleLocalSurfaceFlowOverlayWithSeaIce(
                    *relief.localFlow, stageSample.oceanSurfaceDecomposition, surfaceDirectionUnit,
                    stageElevationMeters, stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb,
                    blendedElevation, blendedTemperature, blendedAlbedo, filterWidthMeters, false, &flowBlendWeight,
                    &flowPatchAlbedo, &breakingFoamFraction, &effectiveSeaIceBlend, &dynamicWaterDepthMeters)) {
                return false;
            }
            stageElevationMeters = blendedElevation;
            stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(blendedElevation);
            stageSample.surfaceTemperatureKelvin = blendedTemperature;
            stageSample.matteAlbedoRgb = blendedAlbedo;
            stageSample.stratigraphy.valid = false;
            if (relief.localFlow->fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
                stageSample.oceanSurfaceDecomposition.hasWater = dynamicWaterDepthMeters > 0.0;
                stageSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters = dynamicWaterDepthMeters;
                stageSample.oceanSurfaceDecomposition.seaIceBlendWeight = effectiveSeaIceBlend;
                stageSample.breakingWaveFoamFraction = breakingFoamFraction;
            }
            if (stageSample.impactCraterOptical.active) {
                stageSample.impactCraterOptical.overlayBlendWeight =
                    std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
                stageSample.impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedo;
            }
            return true;
        };
        appliedLocalFlow = applyFlowOverlay(dualSample.primary, dualSample.primaryElevationMeters);
        if (appliedLocalFlow) {
            if (dualSample.hasDistinctSecondary) {
                static_cast<void>(applyFlowOverlay(dualSample.secondary, dualSample.secondaryElevationMeters));
            } else {
                syncSecondaryFromPrimary();
            }
        }
    }
    if (!appliedLocalFlow) {
        const bool primaryApplied =
            applyChunkMagmaCrustToPlanetarySample(crustContext, surfaceDirectionUnit, filterWidthMeters,
                                                  dualSample.primary, dualSample.primaryElevationMeters);
        appliedAnyMagmaCrustInOut = appliedAnyMagmaCrustInOut || primaryApplied;
        if (dualSample.hasDistinctSecondary) {
            appliedAnyMagmaCrustInOut =
                applyChunkMagmaCrustToPlanetarySample(crustContext, surfaceDirectionUnit, filterWidthMeters,
                                                      dualSample.secondary, dualSample.secondaryElevationMeters) ||
                appliedAnyMagmaCrustInOut;
        } else if (primaryApplied) {
            syncSecondaryFromPrimary();
        }
    }
    const auto applyStageOverlay = [&](const auto& overlayFunction) noexcept {
        overlayFunction(dualSample.primary, dualSample.primaryElevationMeters);
        if (dualSample.hasDistinctSecondary) {
            overlayFunction(dualSample.secondary, dualSample.secondaryElevationMeters);
        } else {
            syncSecondaryFromPrimary();
        }
    };
    if (usesReliefOverlay && relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        applyStageOverlay(
            [&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample, double& stageElevationMeters) noexcept {
                if (engine::surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                        *relief.liveBolideCraters, surfaceDirectionUnit, stageElevationMeters,
                        stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb, includeDepositedBolideVoxels,
                        &stageSample.impactCraterOptical)) {
                    stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(stageElevationMeters);
                    stageSample.stratigraphy.valid = false;
                }
            });
    }
    if (usesReliefOverlay && relief.liveSeismicEdits &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        applyStageOverlay([&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample,
                              double& stageElevationMeters) noexcept {
            if (engine::seismicMechanics::applyLiveSeismicLedgerOverlay(
                    *relief.liveSeismicEdits, surfaceDirectionUnit, stageElevationMeters,
                    stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb, includeDepositedBolideVoxels)) {
                stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(stageElevationMeters);
                stageSample.stratigraphy.valid = false;
            }
        });
    }
    return dualSample;
}

} // namespace derivean::render::world
