#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>

namespace derivean::engine::surfaceExplorer {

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
           (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) ||
           (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()));
}

void compositeSurfaceReliefOverlays(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                    bool usePhotometricAreaAverage, bool includeDepositedBolideVoxels,
                                    SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut) noexcept {
    // Magma-ocean crust relief, albedo, and thermal skin belong exclusively to terrain-archetypes
    // (MoltenSilicateOcean). Preserve true authoritative planetary bulk temperature and elevation on molten columns so
    // Band A, Band B, Band C, and HUD telemetry never inherit legacy magma-crust elevation canyons or chilled 773 K
    // overwrites.
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        if (relief.localFlow->useUniformAmbientShaderCooling) {
            sampleInOut.surfaceTemperatureKelvin =
                evaluateAmbientQuiescentSkinTemperatureKelvin(*relief.localFlow, sampleInOut.surfaceTemperatureKelvin);
        }
        if (!relief.localFlow->ambientOnly) {
            static_cast<void>(applyLocalSurfaceFlowOverlayToSurfaceSample(*relief.localFlow, surfaceDirection, 0.25,
                                                                          usePhotometricAreaAverage, sampleInOut,
                                                                          elevationMetersInOut));
        }
    }
    static_cast<void>(applyLiveSurfaceEditLedgersToSample(relief, surfaceDirection, includeDepositedBolideVoxels,
                                                          sampleInOut, elevationMetersInOut));
}

} // namespace derivean::engine::surfaceExplorer
