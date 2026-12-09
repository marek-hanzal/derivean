#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

namespace derivean::application {

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    using namespace simulation::postImpact;
    const auto patch = evaluatePostImpactPatch(request.seconds, request.centerConvection);
    if (!patch) return std::nullopt;
    const auto& center = patch->columns[postImpactPatchCenterIndex];
    double referenceTemperature = center.surfaceTemperatureKelvin;
    double referenceVolumeChange = center.volumeChangeCubicMetersPerSquareMeter;
    if (request.centerConvection == MantleConvection::Disabled && request.seconds > 0.0) {
        const auto reference = evaluatePostImpactCooling(request.seconds);
        if (!reference) return std::nullopt;
        referenceTemperature = reference->surfaceTemperatureKelvin;
        referenceVolumeChange = reference->volumeChangeCubicMetersPerSquareMeter;
    }
    return SurfaceCoolingReadings{referenceTemperature, *patch, request.centerConvection, referenceVolumeChange};
}

} // namespace derivean::application
