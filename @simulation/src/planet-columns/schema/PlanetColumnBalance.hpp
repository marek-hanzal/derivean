#pragma once

#include "planet-columns/schema/BolideConservationLedger.hpp"

namespace derivean::simulation::planetColumns {

// Exact Neumaier-summed conserved mass, energy, and momentum ledger across the entire planet.
struct PlanetColumnBalance {
    double coreMassKilograms = 0.0;
    double surfaceIronMassKilograms = 0.0;
    double mantleMassKilograms = 0.0;
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double waterMassKilograms = 0.0;
    double totalMassKilograms = 0.0;

    double coreInternalEnergyJoules = 0.0;
    double mantleInternalEnergyJoules = 0.0;
    double crustInternalEnergyJoules = 0.0;
    double totalInternalEnergyJoules = 0.0;

    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyCompensationJoules = 0.0;
    double cumulativeSolarInputEnergyJoules = 0.0;
    double cumulativeSolarInputEnergyCompensationJoules = 0.0;
    double cumulativeRadiogenicHeatJoules = 0.0;
    double cumulativeRadiogenicHeatCompensationJoules = 0.0;
    BolideConservationLedger bolideLedger{};

    double minimumSurfaceTemperatureKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double meanMantleTemperatureKelvin = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
};

} // namespace derivean::simulation::planetColumns
