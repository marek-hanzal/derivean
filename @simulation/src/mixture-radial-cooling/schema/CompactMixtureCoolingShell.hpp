#pragma once

#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

namespace derivean::simulation::mixtureRadialCooling {

struct CompactMixtureCoolingShell {
    double enthalpyChangeJoulesPerSquareMeter;
    mixtureCooling::MixtureEquilibrium equilibrium;
    double inwardConvectiveConductanceWattsPerSquareMeterKelvin;
};

} // namespace derivean::simulation::mixtureRadialCooling
