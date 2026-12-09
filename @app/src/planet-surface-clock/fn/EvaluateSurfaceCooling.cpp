#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"

namespace derivean::application {

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    using namespace simulation::postImpact;
    const auto patch = evaluatePostImpactPatch(request.seconds, request.centerConvection, coolingSamplesPerDoubling, surfaceLedgeBondGeometry);
    if (!patch) return std::nullopt;
    const auto ledge = evaluatePostImpactLedge(patch->centerLidBond, request.seconds,
        surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    if (!ledge) return std::nullopt;
    const auto& center = patch->columns[postImpactPatchCenterIndex];
    double referenceTemperature = center.surfaceTemperatureKelvin;
    double referenceVolumeChange = center.volumeChangeCubicMetersPerSquareMeter;
    if (request.centerConvection == MantleConvection::Disabled && request.seconds > 0.0) {
        const auto reference = evaluatePostImpactCooling(request.seconds);
        if (!reference) return std::nullopt;
        referenceTemperature = reference->surfaceTemperatureKelvin;
        referenceVolumeChange = reference->volumeChangeCubicMetersPerSquareMeter;
    }
    return SurfaceCoolingReadings{referenceTemperature, *patch, request.centerConvection, referenceVolumeChange, *ledge};
}

} // namespace derivean::application
