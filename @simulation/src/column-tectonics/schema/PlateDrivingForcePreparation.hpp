#pragma once

namespace derivean::simulation::columnTectonics {

// Summary returned by plate driving-force preparation for downstream rheology and warm-start seeding.
struct PlateDrivingForcePreparation {
    double dryYieldStiffeningMultiplier = 1.0;
    double meanMantleTemperatureKelvin = 1600.0;
    bool hasCommittedPlateVelocity = false;
};

} // namespace derivean::simulation::columnTectonics
