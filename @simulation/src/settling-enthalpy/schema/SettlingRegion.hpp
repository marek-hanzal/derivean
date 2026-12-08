#pragma once

#include "settling-enthalpy/schema/CoupledShellReading.hpp"
#include "settling-enthalpy/schema/SettlingInventory.hpp"

#include <vector>

namespace derivean::simulation::settlingEnthalpy {

struct SettlingRegion {
    std::vector<double> initialDispersedVolumeFractions;
    std::vector<CoupledShellReading> shells;
    SettlingInventory initial;
    SettlingInventory current;
    double lowestInteriorFaceInwardDispersedMassKilograms = 0.0;
    double lowestInteriorFaceInwardEnthalpyJoules = 0.0;
};

} // namespace derivean::simulation::settlingEnthalpy
