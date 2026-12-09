#pragma once

#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"
#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"

namespace derivean::application {

struct SurfaceCoolingReadings {
    double referenceTemperatureKelvin;
    simulation::postImpact::PostImpactPatchReadings patch;
    simulation::postImpact::MantleConvection centerConvection;
    double referenceVolumeChangeCubicMetersPerSquareMeter;
    simulation::postImpact::PostImpactLedgeReading ledge;
    simulation::postImpact::PostImpactLedgeReading strip;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> planet;
};

} // namespace derivean::application
