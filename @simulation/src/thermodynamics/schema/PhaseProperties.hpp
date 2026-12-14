#pragma once

namespace derivean::simulation::thermodynamics {
// All specific contributions use one kilogram of the entire component, including both phases.
struct PhaseProperties {
    double liquidMassFraction;
    double solidVolumeCubicMetersPerKilogram;
    double liquidVolumeCubicMetersPerKilogram;
    double specificInternalEnergyJoulesPerKilogram;
    double specificEntropyJoulesPerKilogramKelvin;
};
} // namespace derivean::simulation::thermodynamics
