#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

namespace derivean::application {

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    using namespace simulation::postImpact;
    const auto columns = evaluatePostImpactColumnPair(request.seconds, request.eastConvection);
    if (!columns) return std::nullopt;
    double referenceTemperature = columns->west.surfaceTemperatureKelvin;
    double referenceVolumeChange = columns->west.volumeChangeCubicMetersPerSquareMeter;
    if (request.eastConvection == MantleConvection::Disabled) {
        const auto reference = evaluatePostImpactCooling(request.seconds);
        if (!reference) return std::nullopt;
        referenceTemperature = reference->surfaceTemperatureKelvin;
        referenceVolumeChange = reference->volumeChangeCubicMetersPerSquareMeter;
    }
    return SurfaceCoolingReadings{referenceTemperature, *columns, request.eastConvection, referenceVolumeChange};
}

} // namespace derivean::application
