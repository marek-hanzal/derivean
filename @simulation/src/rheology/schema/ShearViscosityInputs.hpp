#pragma once

namespace derivean::simulation::rheology {

// Data-driven continuum inputs for the shared Karato & Wu (1993) + Costa et al. (2009) shear viscosity law.
// All material parameters originate directly from MaterialEquationOfState without material-specific branches.
struct ShearViscosityInputs {
    double temperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double liquidFraction = 0.0;
    double liquidViscosityPascalSeconds = 0.0;
    double solidReferenceViscosityPascalSeconds = 0.0;
    double meltPercolationThreshold = 0.40;
    double pressurePascals = 0.0;
    double solidActivationEnergyJoulesPerMole = 0.0;
    double activationVolumeCubicMetersPerMole = 0.0;
    double solidReferenceTemperatureKelvin = 0.0;
    double solidReferencePressurePascals = 0.0;
    double highPressureCreepTransitionPressurePascals = 0.0;
    double highPressureCreepTransitionWidthPascals = 0.0;
    double highPressureCreepViscosityMultiplier = 1.0;
};

} // namespace derivean::simulation::rheology
