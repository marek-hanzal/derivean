#pragma once

#include "settling-enthalpy/schema/CoupledShellReading.hpp"

namespace derivean::simulation::settlingInterface {

struct SettlingInterfaceCoolingState {
    settlingEnthalpy::CoupledShellReading inner;
    settlingEnthalpy::CoupledShellReading outer;
    double surfaceTemperatureKelvin;
    double currentInwardFlowKilogramsPerSquareMeterSecond;
    double displacedMassKilogramsPerSquareMeter;
    double emittedJoulesPerSquareMeter;
    double localGravitationalHeatJoulesPerSquareMeter;
    double materialEnthalpyChangeJoulesPerSquareMeter;
    double bindingEnergyChangeJoulesPerSquareMeter;
    double totalDispersedMassKilogramsPerSquareMeter;
    double totalCarrierMassKilogramsPerSquareMeter;
};

} // namespace derivean::simulation::settlingInterface
