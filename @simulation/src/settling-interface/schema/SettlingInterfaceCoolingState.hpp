#pragma once

#include "settling-enthalpy/schema/CoupledShellReading.hpp"

namespace derivean::simulation::settlingInterface {

struct SettlingInterfaceCoolingState {
    settlingEnthalpy::CoupledShellReading inner;
    settlingEnthalpy::CoupledShellReading outer;
    double surfaceTemperatureKelvin;
    // Transport readings are per interface area. Stocks and energy readings are per outer surface area.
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
