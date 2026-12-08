#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearState.hpp"

namespace derivean::simulation::inclinedShearRelease {

struct InclinedShearResponse {
    elastoplasticShear::ElastoplasticShearState layer;
    double elapsedSeconds;
    double elasticQuarterPeriodSeconds;
    double gravityForceAlongSlopeNewtons;
    double heightDropMeters;
    double speedAlongSlopeMetersPerSecond;
    double gravityWorkJoules;
    double kineticEnergyJoules;
    double workReturnedToFixtureJoules;
};

} // namespace derivean::simulation::inclinedShearRelease
