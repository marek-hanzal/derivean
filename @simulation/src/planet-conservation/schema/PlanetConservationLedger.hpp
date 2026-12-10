#pragma once

namespace derivean::simulation::planetConservation {

struct PlanetConservationLedger {
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double storedEnergyLossJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
    double relativeEnergyBalanceResidual = 0.0;
    double minimumSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double areaWeightedMeanSurfaceTemperatureKelvin = 0.0;
    double solidLidVolumeChangeCubicMeters = 0.0;
    bool energyBalanceWithinTolerance = true;
};

} // namespace derivean::simulation::planetConservation
