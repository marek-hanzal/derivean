#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

namespace derivean::application {

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    using namespace simulation::postImpact;
    using namespace engine::surfaceExplorer;
    constexpr LidBondGeometry bond{1.0 / surfaceCellsPerMeter, surfaceVoxelHeightMeters};
    const auto patch = evaluatePostImpactPatch(request.seconds, request.centerConvection, coolingSamplesPerDoubling, bond);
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
