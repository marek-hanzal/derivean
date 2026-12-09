#pragma once

namespace derivean::simulation::postImpact {

struct PostImpactCoolingState {
    double surfaceTemperatureKelvin;
    double oneMeterTemperatureKelvin;
    double tenMetersTemperatureKelvin;
    double centerTemperatureKelvin;
    double solidSurfaceDepthMeters;
    double storedEnergyLossJoules;
    double radiatedEnergyJoules;
    double radiatedPowerWatts;
    double mantleMassKilograms;
    double coreMassKilograms;
    double peakMantleConvectivePowerWatts;
    double volumeChangeCubicMetersPerSquareMeter;
};

} // namespace derivean::simulation::postImpact
