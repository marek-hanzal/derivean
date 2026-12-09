#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereShellReading.hpp"
#include "radial-cooling/schema/ConvectiveHeatReadings.hpp"

#include <vector>

namespace derivean::simulation::coolingSettlingSphere {

struct CoupledSphereState {
    std::vector<CoupledSphereShellReading> shells;
    double surfaceTemperatureKelvin;
    double solidCarrierLayerDepthMeters;
    double dispersedMassKilograms;
    double carrierMassKilograms;
    double depositedHeatJoules;
    double enthalpyChangeJoules;
    double bindingEnergyChangeJoules;
    double emittedJoules;
    radialCooling::ConvectiveHeatReadings convection{};
};

} // namespace derivean::simulation::coolingSettlingSphere
