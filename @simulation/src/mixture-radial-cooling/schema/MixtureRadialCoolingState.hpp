#pragma once

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureRadialCoolingState {
    double surfaceTemperatureKelvin;
    double oneMeterTemperatureKelvin;
    double tenMetersTemperatureKelvin;
    double centerTemperatureKelvin;
    double storedEnergyLossJoules;
    double radiatedEnergyJoules;
    double radiatedPowerWatts;
    double dispersedMassKilograms;
    double carrierMassKilograms;
};

} // namespace derivean::simulation::mixtureRadialCooling
