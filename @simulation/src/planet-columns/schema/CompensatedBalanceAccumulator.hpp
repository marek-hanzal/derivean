#pragma once

#include "matter/fn/MaterialTotals.hpp"

#include <limits>

namespace derivean::simulation::planetColumns {

// Compensated Neumaier accumulator for deterministic planet-column mass, enthalpy, and extrema reductions.
struct CompensatedBalanceAccumulator {
    world::CompensatedSum mantleMass{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum felsicMass{};
    world::CompensatedSum surfaceIronMass{};
    world::CompensatedSum crustalPoreFluidMass{};
    world::CompensatedSum spatialEvaporiteMass{};
    world::CompensatedSum crustalPoreCarbonateSoluteMass{};
    world::CompensatedSum crustalPoreSilicaAndIronSoluteMass{};
    world::CompensatedSum crustalPoreHaliteSoluteMass{};
    world::CompensatedSum waterMass{};
    world::CompensatedSum surfaceIceMass{};
    world::CompensatedSum continentalIceMass{};
    world::CompensatedSum spatialCrustCarbonateMass{};
    world::CompensatedSum spatialVegetationCarbonMass{};
    world::CompensatedSum weightedSeaIceSolidAngle{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum lithosphericGravitationalPotentialEnergy{};
    world::CompensatedSum lithosphericKineticEnergy{};
    world::CompensatedSum mantleKineticEnergy{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum totalAbsoluteBasalHeatPowerWatts{};
    world::CompensatedSum totalNetSurfaceHeatPowerWatts{};
    world::CompensatedSum solidAngleSum{};
    double maximumCrustAgeSeconds = 0.0;
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
};

} // namespace derivean::simulation::planetColumns
