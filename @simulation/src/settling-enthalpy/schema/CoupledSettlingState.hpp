#pragma once

#include "settling-enthalpy/schema/CoupledShellReading.hpp"

namespace derivean::simulation::settlingEnthalpy {

struct CoupledSettlingState {
    CoupledShellReading inner;
    CoupledShellReading outer;
    double inwardDispersedMassKilograms;
    double inwardAdvectedEnthalpyJoules;
    double initialThermalEnthalpyJoules;
    double initialGravitationalEnergyJoules;
    double gravitationalEnergyJoules;
};

} // namespace derivean::simulation::settlingEnthalpy
