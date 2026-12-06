#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetDiagnostics {
    double elapsedTimeSeconds = 0.0;
    std::uint64_t completedStepCount = 0;

    double totalFluidMassKilograms = 0.0;
    double relativeMassDrift = 0.0;
    double totalThermalEnergyJoules = 0.0;
    double totalRadiatedEnergyJoules = 0.0;
    double instantaneousRadiatedPowerWatts = 0.0;
    double relativeThermalEnergyDrift = 0.0;
    double relativeEnergyBudgetDrift = 0.0;
    double totalMechanicalEnergyJoules = 0.0;

    double minimumDepthMeters = 0.0;
    double meanDepthMeters = 0.0;
    double maximumDepthMeters = 0.0;

    double minimumTemperatureKelvin = 0.0;
    double meanTemperatureKelvin = 0.0;
    double maximumTemperatureKelvin = 0.0;
    double meanSolidFraction = 0.0;

    double maximumFlowSpeedMetersPerSecond = 0.0;
    double courantFriedrichsLewyNumber = 0.0;
};

} // namespace derivean::simulation::planet
