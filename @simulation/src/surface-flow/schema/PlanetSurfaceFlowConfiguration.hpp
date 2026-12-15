#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"

namespace derivean::simulation::surfaceFlow {

struct PlanetSurfaceFlowConfiguration {
    SurfaceFlowConfiguration solverConfiguration{
        .enableThermalEvolution = false,
        .enablePhaseExchange = false,
        .enableViscousHeating = true,
        .coolDryBedSurface = false,
    };
    astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    bool enableTidalPotential = true;
    double maximumCellTransferFraction = defaultMaximumPlanetarySurfaceTransferFraction;
    double speciesMassConservationRelativeTolerance = defaultSpeciesMassConservationRelativeTolerance;
    double energyBalanceRelativeTolerance = defaultPlanetEnergyBalanceRelativeTolerance;
};

} // namespace derivean::simulation::surfaceFlow
