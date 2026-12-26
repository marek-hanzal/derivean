#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

// Shared molten-crust fallback when localFlow is absent, ensuring single-stage and dual-stage samplers agree on
// elevation, surface temperature, matte albedo, stratigraphy invalidation, and crater overlay blending.
void applyFallbackPlanetaryMagmaOceanCrust(const PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirection,
                                           bool usePhotometricAreaAverage, SurfaceMaterialSample& sample,
                                           double& elevationMetersInOut) noexcept {
    if (!planetary.hasAuthoritativeMoltenSurface) {
        return;
    }
    const double resolvedSolidusKelvin = sample.solidusTemperatureKelvin > 0.0f
                                             ? static_cast<double>(sample.solidusTemperatureKelvin)
                                             : defaultMagmaCrustSolidusKelvin;
    const double resolvedLiquidusKelvin = sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin
                                              ? static_cast<double>(sample.liquidusTemperatureKelvin)
                                              : defaultMagmaCrustLiquidusKelvin;
    const double resolvedPercolation =
        (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
            ? static_cast<double>(sample.meltPercolationThreshold)
            : 0.40;
    const double resolvedBulkTemperatureKelvin = resolveAuthoritativeMoltenBulkTemperatureKelvin(
        static_cast<double>(sample.surfaceTemperatureKelvin), resolvedSolidusKelvin, resolvedLiquidusKelvin,
        static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
        resolvedPercolation);
    if (!canEvaluateMagmaOceanCrust(resolvedBulkTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
                                    static_cast<double>(sample.mobileFluidDepthMeters), sample.hasNearbyMoltenFluid)) {
        return;
    }
    const std::uint64_t planetarySeed = derivePlanetaryBasaltCrustSeed(planetary.planetSeed);
    const MagmaOceanCrustSample crust = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = surfaceDirection,
            .planetRadiusMeters = planetary.referenceRadiusMeters,
            .bulkTemperatureKelvin = resolvedBulkTemperatureKelvin,
            .solidusTemperatureKelvin = resolvedSolidusKelvin,
            .liquidusTemperatureKelvin = resolvedLiquidusKelvin,
            .mobileDepthMeters = static_cast<double>(sample.mobileFluidDepthMeters),
            .liquidMassFraction = static_cast<double>(sample.liquidMassFraction),
            .meltPercolationThreshold = resolvedPercolation,
            .elapsedSeconds = 0.0,
            .filterWidthMeters = 0.25,
            .worldCrustSeed = planetarySeed,
            .hasNearbyMoltenFluid = sample.hasNearbyMoltenFluid,
            .photometricAreaAverageOnly = usePhotometricAreaAverage,
        },
        sample.matteAlbedoRgb);
    if (crust.crustActivityWeight > 1.0e-5f) {
        elevationMetersInOut += crust.elevationDeltaMeters;
        sample.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sample.surfaceTemperatureKelvin = crust.surfaceTemperatureKelvin;
        sample.matteAlbedoRgb = crust.matteAlbedoRgb;
        sample.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(
            sample.opticalProperties, std::clamp(crust.crustActivityWeight, 0.0f, 1.0f),
            sample.surfaceTemperatureKelvin);
        sample.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
            sample.layerStack, crust.unblendedCrustAlbedoRgb, std::clamp(crust.crustActivityWeight, 0.0f, 1.0f),
            sample.surfaceTemperatureKelvin);
        clearSurfaceSampleOceanWaterState(sample);
        if (sample.impactCraterOptical.active) {
            sample.impactCraterOptical.overlayBlendWeight = std::clamp(crust.crustActivityWeight, 0.0f, 1.0f);
            sample.impactCraterOptical.overlayAlbedoRgb = crust.matteAlbedoRgb;
        }
    }
}

} // namespace

double resolvePlanetarySampleMoltenBulkTemperatureKelvin(const SurfaceMaterialSample& sample,
                                                         const LocalSurfaceFlowSnapshot* localFlow,
                                                         double surfaceTemperatureOverrideKelvin,
                                                         double fallbackSolidusKelvin, double fallbackLiquidusKelvin,
                                                         double fallbackPercolation) noexcept {
    const double effectiveSurfaceTemperatureKelvin = surfaceTemperatureOverrideKelvin >= 0.0
                                                         ? surfaceTemperatureOverrideKelvin
                                                         : static_cast<double>(sample.surfaceTemperatureKelvin);
    const bool hasSampleMeltingWindow =
        sample.solidusTemperatureKelvin > 0.0f && sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin;
    const bool hasFlowMeltingWindow = localFlow != nullptr && localFlow->ambientSkinSolidusKelvin > 0.0 &&
                                      localFlow->ambientSkinLiquidusKelvin > localFlow->ambientSkinSolidusKelvin;
    const double resolvedSolidusKelvin =
        hasSampleMeltingWindow ? static_cast<double>(sample.solidusTemperatureKelvin)
                               : (hasFlowMeltingWindow ? localFlow->ambientSkinSolidusKelvin : fallbackSolidusKelvin);
    const double resolvedLiquidusKelvin =
        hasSampleMeltingWindow ? static_cast<double>(sample.liquidusTemperatureKelvin)
                               : (hasFlowMeltingWindow ? localFlow->ambientSkinLiquidusKelvin : fallbackLiquidusKelvin);
    const double resolvedPercolation =
        (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
            ? static_cast<double>(sample.meltPercolationThreshold)
            : ((localFlow != nullptr && localFlow->ambientSkinPercolationThreshold > 0.0 &&
                localFlow->ambientSkinPercolationThreshold < 1.0)
                   ? localFlow->ambientSkinPercolationThreshold
                   : fallbackPercolation);
    return resolveAuthoritativeMoltenBulkTemperatureKelvin(
        effectiveSurfaceTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
        static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
        resolvedPercolation);
}

bool hasAnyActiveSurfaceReliefOverlay(const SurfaceRelief& relief) noexcept {
    return (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) ||
           (relief.planetaryCells && relief.planetaryCells->hasAuthoritativeMoltenSurface) ||
           (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) ||
           (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()));
}

void compositeSurfaceReliefOverlays(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                    bool usePhotometricAreaAverage, bool includeDepositedBolideVoxels,
                                    SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut) noexcept {
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        const float rawPlanetaryTemperatureKelvin = sampleInOut.surfaceTemperatureKelvin;
        sampleInOut.surfaceTemperatureKelvin =
            evaluateAmbientQuiescentSkinTemperatureKelvin(*relief.localFlow, rawPlanetaryTemperatureKelvin);
        float blendedTemperature = sampleInOut.surfaceTemperatureKelvin;
        float crustActivityWeight = 0.0f;
        glm::vec3 blendedAlbedo = sampleInOut.matteAlbedoRgb;
        glm::vec3 unblendedCrustAlbedo{0.048f, 0.045f, 0.043f};
        if (applyLocalSurfaceFlowOverlayToSurfaceSample(*relief.localFlow, surfaceDirection, 0.25,
                                                        usePhotometricAreaAverage, sampleInOut, elevationMetersInOut)) {
        } else if (applyMagmaOceanCrustToFlowOverlay(
                       *relief.localFlow, surfaceDirection, 0.25,
                       resolvePlanetarySampleMoltenBulkTemperatureKelvin(
                           sampleInOut, relief.localFlow.get(), static_cast<double>(rawPlanetaryTemperatureKelvin)),
                       static_cast<double>(sampleInOut.mobileFluidDepthMeters),
                       static_cast<double>(sampleInOut.liquidMassFraction), elevationMetersInOut, blendedTemperature,
                       blendedAlbedo, sampleInOut.hasNearbyMoltenFluid, usePhotometricAreaAverage,
                       static_cast<double>(sampleInOut.solidusTemperatureKelvin),
                       static_cast<double>(sampleInOut.liquidusTemperatureKelvin),
                       static_cast<double>(sampleInOut.meltPercolationThreshold), &crustActivityWeight,
                       &unblendedCrustAlbedo)) {
            sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
            sampleInOut.surfaceTemperatureKelvin = blendedTemperature;
            sampleInOut.matteAlbedoRgb = blendedAlbedo;
            sampleInOut.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(
                sampleInOut.opticalProperties, std::clamp(crustActivityWeight, 0.0f, 1.0f), blendedTemperature);
            sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
                sampleInOut.layerStack, unblendedCrustAlbedo, std::clamp(crustActivityWeight, 0.0f, 1.0f),
                blendedTemperature);
            clearSurfaceSampleOceanWaterState(sampleInOut);
            if (sampleInOut.impactCraterOptical.active) {
                sampleInOut.impactCraterOptical.overlayBlendWeight = std::clamp(crustActivityWeight, 0.0f, 1.0f);
                sampleInOut.impactCraterOptical.overlayAlbedoRgb = blendedAlbedo;
            }
        }
    } else if (relief.planetaryCells && relief.planetaryCells->hasAuthoritativeMoltenSurface) {
        applyFallbackPlanetaryMagmaOceanCrust(*relief.planetaryCells, surfaceDirection, usePhotometricAreaAverage,
                                              sampleInOut, elevationMetersInOut);
    }
    const auto finalizeVolcanicLedgerEdit = [&]() noexcept {
        sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sampleInOut.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(
            sampleInOut.opticalProperties, 1.0f, sampleInOut.surfaceTemperatureKelvin);
        sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
            sampleInOut.layerStack, sampleInOut.matteAlbedoRgb, 1.0f, sampleInOut.surfaceTemperatureKelvin);
        clearSurfaceSampleOceanWaterState(sampleInOut);
    };
    if (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
        surfaceBolides::applyLiveBolideCraterLedgerOverlay(
            *relief.liveBolideCraters, surfaceDirection, elevationMetersInOut, sampleInOut.surfaceTemperatureKelvin,
            sampleInOut.matteAlbedoRgb, includeDepositedBolideVoxels, &sampleInOut.impactCraterOptical)) {
        finalizeVolcanicLedgerEdit();
    }
    if (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
        seismicMechanics::applyLiveSeismicLedgerOverlay(*relief.liveSeismicEdits, surfaceDirection,
                                                        elevationMetersInOut, sampleInOut.surfaceTemperatureKelvin,
                                                        sampleInOut.matteAlbedoRgb, includeDepositedBolideVoxels)) {
        finalizeVolcanicLedgerEdit();
    }
}

} // namespace derivean::engine::surfaceExplorer
