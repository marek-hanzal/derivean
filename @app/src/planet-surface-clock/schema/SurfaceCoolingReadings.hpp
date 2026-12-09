#pragma once

#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

namespace derivean::application {

struct SurfaceCoolingReadings {
    double referenceTemperatureKelvin;
    simulation::postImpact::PostImpactPatchReadings patch;
    simulation::postImpact::MantleConvection centerConvection;
    double referenceVolumeChangeCubicMetersPerSquareMeter;
};

} // namespace derivean::application
