#pragma once

#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureCoolingIteration {
    double trialChangeJoulesPerSquareMeter = 0.0;
    double evaluatedEnthalpyJoulesPerSquareMeter = 0.0;
    mixtureCooling::MixtureEquilibrium equilibrium{};
    double unforcedTemperatureKelvin = 0.0;
    double outwardFluxResponseSquareMeterKelvinsPerWatt = 0.0;
    double uncoupledFraction = 0.0;
    double inwardHeatingAtReferenceWattsPerSquareMeter = 0.0;
    bool inwardConvectionActive = false;
};

} // namespace derivean::simulation::mixtureRadialCooling
