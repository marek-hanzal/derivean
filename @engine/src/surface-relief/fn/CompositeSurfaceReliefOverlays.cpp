#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"

namespace derivean::engine::surfaceExplorer {

bool hasAnyActiveSurfaceReliefOverlay(const SurfaceRelief& relief) noexcept {
    return (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) ||
           (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) ||
           (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()));
}

void compositeSurfaceReliefOverlays(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                    bool usePhotometricAreaAverage, bool includeDepositedBolideVoxels,
                                    SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut) noexcept {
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
