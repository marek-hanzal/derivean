#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"

#include <cstdint>

namespace derivean::simulation::radialMechanics {

struct RadialMechanicsConfiguration {
    bool enableBuoyancySettling = true;
    bool enableHydrostaticEquilibrium = true;
    bool enableTidalPotential = true;
    astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    double maximumSettlingFractionPerSubstep = defaultMaximumSettlingFractionPerSubstep;
    std::uint32_t maximumSettlingSubsteps = defaultMaximumSettlingSubsteps;
    std::uint32_t maximumHydrostaticIterations = defaultMaximumHydrostaticIterations;
    double hydrostaticRelativeRadiusTolerance = defaultHydrostaticRelativeRadiusTolerance;
    double speciesMassConservationRelativeTolerance = defaultSpeciesMassConservationRelativeTolerance;
    double energyBalanceRelativeTolerance = defaultRadialEnergyBalanceRelativeTolerance;
};

} // namespace derivean::simulation::radialMechanics
