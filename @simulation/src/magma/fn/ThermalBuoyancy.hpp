#pragma once

#include "interior/schema/MantleShell.hpp"

namespace derivean::simulation::magma {

// Linear thermal perturbation about the common isobaric state. The reference
// density alone carries mass in the anelastic approximation (Davies et al., A1).
[[nodiscard]] inline double thermalDensityAnomaly(const interior::MantleShell& shell,
                                                  double temperatureDifferenceKelvin) noexcept {
    return -shell.referenceDensityKilogramsPerCubicMeter * shell.thermalExpansionPerKelvin *
           temperatureDifferenceKelvin;
}

[[nodiscard]] inline double outwardBuoyancy(const interior::MantleShell& shell, double densityAnomaly) noexcept {
    return -shell.gravityMetersPerSecondSquared * densityAnomaly / shell.referenceDensityKilogramsPerCubicMeter;
}

} // namespace derivean::simulation::magma
