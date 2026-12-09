#pragma once

namespace derivean::simulation::postImpact {

struct PostImpactColumnReadings {
    double surfaceTemperatureKelvin;
    double solidDepthMeters;
    double storedEnergyLossJoulesPerSquareMeter;
    double radiatedEnergyJoulesPerSquareMeter;
    double volumeChangeCubicMetersPerSquareMeter;
    double solidCoolingVolumeChangeCubicMetersPerSquareMeter;
};

} // namespace derivean::simulation::postImpact
