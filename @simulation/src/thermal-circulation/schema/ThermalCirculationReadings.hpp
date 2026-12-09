#pragma once

namespace derivean::simulation::thermalCirculation {

struct ThermalCirculationReadings {
    double drivingPressurePascals;
    double upwardSpeedInLeftLegMetersPerSecond;
    double signedInterfaceTravelMeters;
    double incomingPlugLegVolumeFraction;
    double massKilograms;
    double releasedGravitationalEnergyJoules;
    double kineticEnergyJoules;
    double viscousHeatJoules;
};

} // namespace derivean::simulation::thermalCirculation
