#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {
namespace {

void finalizeNonWaterOverlaySurfaceSample(engine::surfaceExplorer::SurfaceMaterialSample& sample,
                                          double elevationMeters, float overlayCoverageWeight = 1.0f) noexcept {
    sample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(elevationMeters);
    sample.opticalProperties = engine::surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
        sample.opticalProperties, overlayCoverageWeight, sample.surfaceTemperatureKelvin);
    engine::surfaceExplorer::clearSurfaceSampleOceanWaterState(sample);
}

} // namespace

ChunkMagmaCrustContext makeChunkMagmaCrustContext(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                  const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                  double radiusMeters) noexcept {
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

bool applyChunkMagmaCrustToPlanetarySample(const ChunkMagmaCrustContext& context, glm::dvec3 surfaceDirectionUnit,
                                           double filterWidthMeters,
                                           engine::surfaceExplorer::SurfaceMaterialSample& sample,
                                           double& elevationMetersInOut,
                                           AppliedMagmaCrustVertexSummary* summaryOut) noexcept {
    if (summaryOut != nullptr) {
        *summaryOut = {};
    }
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
    sample.surfaceTemperatureKelvin = crust.surfaceTemperatureKelvin;
    sample.matteAlbedoRgb = crust.matteAlbedoRgb;
    finalizeNonWaterOverlaySurfaceSample(sample, elevationMetersInOut,
                                         std::clamp(crust.crustActivityWeight, 0.0f, 1.0f));
    if (sample.impactCraterOptical.active) {
        sample.impactCraterOptical.overlayBlendWeight = std::clamp(crust.crustActivityWeight, 0.0f, 1.0f);
        sample.impactCraterOptical.overlayAlbedoRgb = crust.matteAlbedoRgb;
    }
    if (summaryOut != nullptr) {
        summaryOut->moltenPlateWeight = crust.moltenPlateWeight;
        summaryOut->bulkTemperatureKelvin = static_cast<float>(resolvedBulkTemperatureKelvin);
    }
    return true;
}

engine::surfaceExplorer::SurfaceMaterialSample sampleStaticPlanetaryWithMagmaCrust(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    std::uint32_t& hintTriangleIndex, bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
    double filterWidthMeters, bool includeDepositedBolideVoxels, bool& appliedAnyMagmaCrustInOut,
    double& elevationMetersOut, const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    bool elevationOnly, const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    AppliedMagmaCrustVertexSummary* magmaCrustSummaryOut) {
    if (magmaCrustSummaryOut != nullptr) {
        *magmaCrustSummaryOut = {};
    }
    elevationMetersOut = 0.0;
    engine::surfaceExplorer::SurfaceMaterialSample sample = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, surfaceDirectionUnit, hintTriangleIndex, &elevationMetersOut, nullptr, regionalImpactCraters,
        elevationOnly, singleTriangleRegion, filterWidthMeters);
    if (!usesReliefOverlay && !crustContext.enabled) {
        return sample;
    }

    const bool hasLiveFlowOverlay = usesReliefOverlay && relief.localFlow && !relief.localFlow->ambientOnly &&
                                    engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow);
    bool appliedLocalFlow = false;
    if (hasLiveFlowOverlay) {
        const float preFlowSurfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
        const float preFlowMobileDepthMeters = sample.mobileFluidDepthMeters;
        const float preFlowLiquidMassFraction = sample.liquidMassFraction;
        appliedLocalFlow = engine::surfaceExplorer::applyLocalSurfaceFlowOverlayToSurfaceSample(
            *relief.localFlow, surfaceDirectionUnit, filterWidthMeters, false, sample, elevationMetersOut);
        if (appliedLocalFlow && magmaCrustSummaryOut != nullptr && crustContext.enabled &&
            relief.localFlow->fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Magma) {
            const double resolvedSolidus = sample.solidusTemperatureKelvin > 0.0f
                                               ? static_cast<double>(sample.solidusTemperatureKelvin)
                                               : crustContext.solidusTemperatureKelvin;
            const double resolvedLiquidus = sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin
                                                ? static_cast<double>(sample.liquidusTemperatureKelvin)
                                                : crustContext.liquidusTemperatureKelvin;
            const double resolvedPercolation =
                (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
                    ? static_cast<double>(sample.meltPercolationThreshold)
                    : crustContext.meltPercolationThreshold;
            const double resolvedBulk = engine::surfaceExplorer::resolveAuthoritativeMoltenBulkTemperatureKelvin(
                static_cast<double>(preFlowSurfaceTemperatureKelvin), resolvedSolidus, resolvedLiquidus,
                static_cast<double>(preFlowMobileDepthMeters), static_cast<double>(preFlowLiquidMassFraction),
                resolvedPercolation);
            if (resolvedBulk > resolvedSolidus) {
                const double temperatureWeight = engine::surfaceExplorer::magmaCrustSmoothRamp(
                    resolvedBulk, resolvedSolidus,
                    resolvedSolidus + engine::surfaceExplorer::magmaCrustTemperatureGateSpanKelvin);
                const double depthWeight =
                    engine::surfaceExplorer::magmaCrustSmoothRamp(static_cast<double>(preFlowMobileDepthMeters),
                                                                  engine::surfaceExplorer::magmaCrustMinimumDepthMeters,
                                                                  engine::surfaceExplorer::magmaCrustFullDepthMeters);
                const double percolationWeight = engine::surfaceExplorer::magmaCrustSmoothRamp(
                    static_cast<double>(preFlowLiquidMassFraction), std::max(0.0, resolvedPercolation - 0.02),
                    std::min(1.0, resolvedPercolation + 0.08));
                magmaCrustSummaryOut->moltenPlateWeight =
                    static_cast<float>(temperatureWeight * depthWeight * percolationWeight);
                magmaCrustSummaryOut->bulkTemperatureKelvin = static_cast<float>(resolvedBulk);
            }
        }
    }
    if (!appliedLocalFlow && crustContext.enabled) {
        const bool crustApplied = applyChunkMagmaCrustToPlanetarySample(
            crustContext, surfaceDirectionUnit, filterWidthMeters, sample, elevationMetersOut, magmaCrustSummaryOut);
        appliedAnyMagmaCrustInOut = appliedAnyMagmaCrustInOut || crustApplied;
    }
    if (usesReliefOverlay && relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        if (engine::surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                *relief.liveBolideCraters, surfaceDirectionUnit, elevationMetersOut, sample.surfaceTemperatureKelvin,
                sample.matteAlbedoRgb, includeDepositedBolideVoxels, &sample.impactCraterOptical)) {
            finalizeNonWaterOverlaySurfaceSample(sample, elevationMetersOut);
            if (magmaCrustSummaryOut != nullptr) {
                magmaCrustSummaryOut->overriddenByLiveSurfaceEdit = true;
            }
        }
    }
    if (usesReliefOverlay && relief.liveSeismicEdits &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        if (engine::seismicMechanics::applyLiveSeismicLedgerOverlay(
                *relief.liveSeismicEdits, surfaceDirectionUnit, elevationMetersOut, sample.surfaceTemperatureKelvin,
                sample.matteAlbedoRgb, includeDepositedBolideVoxels)) {
            finalizeNonWaterOverlaySurfaceSample(sample, elevationMetersOut);
            if (magmaCrustSummaryOut != nullptr) {
                magmaCrustSummaryOut->overriddenByLiveSurfaceEdit = true;
            }
        }
    }
    return sample;
}

engine::surfaceExplorer::DualStageSurfaceMaterialSample sampleStaticPlanetaryDualStageWithMagmaCrust(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    std::uint32_t& hintTriangleIndex, engine::surfaceExplorer::PlanetaryCascadeEvaluationMode /*evaluationMode*/,
    bool /*cacheOnlyNonBlocking*/, bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
    double filterWidthMeters, bool includeDepositedBolideVoxels, bool& appliedAnyMagmaCrustInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters, bool elevationOnly,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion) {
    engine::surfaceExplorer::DualStageSurfaceMaterialSample dualSample{};
    dualSample.primary = sampleStaticPlanetaryWithMagmaCrust(
        relief, planetary, surfaceDirectionUnit, hintTriangleIndex, usesReliefOverlay, crustContext, filterWidthMeters,
        includeDepositedBolideVoxels, appliedAnyMagmaCrustInOut, dualSample.primaryElevationMeters,
        regionalImpactCraters, elevationOnly, singleTriangleRegion);
    dualSample.secondary = dualSample.primary;
    dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
    return dualSample;
}

} // namespace derivean::render::world
