#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

#include <array>

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureCoolingShell {
    double midpointDepthMeters;
    double initialEnthalpyJoulesPerSquareMeter;
    std::array<mixtureCooling::MixtureConstituent, 2> constituentsPerSquareMeter;
    double inwardConductanceWattsPerSquareMeterKelvin = 0.0;
    double enthalpyChangeJoulesPerSquareMeter = 0.0;
    mixtureCooling::MixtureEquilibrium equilibrium;
};

} // namespace derivean::simulation::mixtureRadialCooling
