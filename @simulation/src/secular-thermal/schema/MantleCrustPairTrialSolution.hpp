#pragma once

namespace derivean::simulation::secularThermal {

// Converged inner (crust, upper-mantle) state evaluated at a candidate surface-skin temperature trial.
struct MantleCrustPairTrialSolution {
    double crustTemperatureKelvin = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double crustMinusSurfaceKelvin = 0.0;
    double derivativeWithRespectToSurface = 0.0;
};

} // namespace derivean::simulation::secularThermal
