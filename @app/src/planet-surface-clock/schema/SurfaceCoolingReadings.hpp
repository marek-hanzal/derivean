#pragma once

#include "post-impact-column-pair/fn/EvaluatePostImpactColumnPair.hpp"

namespace derivean::application {

struct SurfaceCoolingReadings {
    double referenceTemperatureKelvin;
    simulation::postImpact::PostImpactColumnPairReadings columns;
    simulation::postImpact::MantleConvection eastConvection;
    double referenceVolumeChangeCubicMetersPerSquareMeter;
};

} // namespace derivean::application
