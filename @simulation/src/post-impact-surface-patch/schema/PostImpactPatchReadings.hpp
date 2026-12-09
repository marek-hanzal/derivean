#pragma once

#include "post-impact-surface-patch/constant/PostImpactPatchLayout.hpp"
#include "post-impact-surface-patch/schema/PostImpactColumnReadings.hpp"
#include "thermoelastic-strip/schema/ThermoelasticStripResponse.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactPatchReadings {
    std::array<PostImpactColumnReadings, postImpactPatchColumnCount> columns;
    double centerToNeighborsJoulesPerSquareMeter;
    double sidesToCornersJoulesPerSquareMeter;
    double energyResidualJoulesPerSquareMeter;
    thermoelasticStrip::ThermoelasticStripResponse centerLidStress;
};

} // namespace derivean::simulation::postImpact
