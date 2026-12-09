#pragma once

#include "post-impact-column-pair/schema/PostImpactColumnReadings.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactColumnPairReadings {
    PostImpactColumnReadings west;
    PostImpactColumnReadings east;
    double westToEastJoulesPerSquareMeter;
    double energyResidualJoulesPerSquareMeter;
};

} // namespace derivean::simulation::postImpact
