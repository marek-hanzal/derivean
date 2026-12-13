#pragma once

namespace derivean::simulation::magma {

// Local dry material. Chemical reference offsets belong to the recipe.
struct SilicateState {
    double pressurePascals;
    double temperatureKelvin;
    double meltFraction;
    double densityKilogramsPerCubicMeter;
    double internalEnergyJoulesPerKilogram;
    double soundSpeedMetersPerSecond;
};

} // namespace derivean::simulation::magma
