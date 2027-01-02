#pragma once

#include <cstddef>
#include <limits>

namespace derivean::simulation::planetColumns {

// Per-chunk deterministic balance reduction outputs across a contiguous column range.
struct ChunkBalanceTotals {
    double mantleMass = 0.0;
    double basaltMass = 0.0;
    double felsicMass = 0.0;
    double surfaceIronMass = 0.0;
    double crustalPoreFluidMass = 0.0;
    double spatialEvaporiteMass = 0.0;
    double crustalPoreCarbonateSoluteMass = 0.0;
    double crustalPoreSilicaAndIronSoluteMass = 0.0;
    double crustalPoreHaliteSoluteMass = 0.0;
    double waterMass = 0.0;
    double surfaceIceMass = 0.0;
    double continentalIceMass = 0.0;
    double spatialCrustCarbonateMass = 0.0;
    double spatialVegetationCarbonMass = 0.0;
    double weightedSeaIceSolidAngle = 0.0;
    double mantleEnergy = 0.0;
    double mantleEnergyCompensation = 0.0;
    double crustEnergy = 0.0;
    double crustEnergyCompensation = 0.0;
    double lithosphericGravitationalPotentialEnergy = 0.0;
    double lithosphericGravitationalPotentialEnergyCompensation = 0.0;
    double lithosphericKineticEnergy = 0.0;
    double mantleKineticEnergy = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double totalAbsoluteBasalHeatPowerWatts = 0.0;
    double totalNetSurfaceHeatPowerWatts = 0.0;
    double maximumCrustAgeSeconds = 0.0;
    double solidAngle = 0.0;
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    std::size_t firstFailedColumn = std::numeric_limits<std::size_t>::max();
};

} // namespace derivean::simulation::planetColumns
