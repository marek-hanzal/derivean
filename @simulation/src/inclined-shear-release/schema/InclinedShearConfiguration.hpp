#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearSample.hpp"

namespace derivean::simulation::inclinedShearRelease {

struct InclinedShearConfiguration {
    elastoplasticShear::ElastoplasticShearSample layer;
    double massKilograms;
    double gravityMetersPerSecondSquared;
    double slopeRadians;
};

} // namespace derivean::simulation::inclinedShearRelease
