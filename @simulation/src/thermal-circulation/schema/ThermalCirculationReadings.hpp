#pragma once

namespace derivean::simulation::thermalCirculation {

struct ThermalCirculationReadings {
    double drivingPressurePascals;
    double upwardSpeedInLeftLegMetersPerSecond;
    double signedInterfaceTravelMeters;
    double massKilograms;
    double releasedGravitationalEnergyJoules;
    double kineticEnergyJoules;
    double viscousHeatJoules;
};

} // namespace derivean::simulation::thermalCirculation
