#pragma once

#include "coupled-brittle-section/schema/CoupledBrittleReading.hpp"
#include "parallel-brittle-bonds/schema/ParallelBondReading.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"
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
    LidBondReading centerLidBond;
    std::optional<parallelBrittleBonds::ParallelBondReading> centerStripSupports;
    std::optional<coupledBrittleSection::CoupledBrittleReading> centerLidFracture{};
};

} // namespace derivean::simulation::postImpact
