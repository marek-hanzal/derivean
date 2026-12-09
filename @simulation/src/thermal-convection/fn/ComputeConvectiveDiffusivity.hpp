#pragma once

#include "thermal-convection/schema/ThermalConvectionProperties.hpp"

namespace derivean::simulation::thermalConvection {

[[nodiscard]] double computeConvectiveDiffusivitySquareMetersPerSecond(
    double inwardTemperatureGradientKelvinPerMeter,
    double mixingLengthMeters,
    double gravityMetersPerSecondSquared,
    double densityKilogramsPerCubicMeter,
    double solidFraction,
    const ThermalConvectionProperties& properties
) noexcept;

[[nodiscard]] double computeBuoyantDiffusivitySquareMetersPerSecond(
    double buoyancyGradientPerSecondSquared, double mixingLengthMeters, double densityKilogramsPerCubicMeter,
    double solidFraction, const ThermalConvectionProperties& properties
) noexcept;

} // namespace derivean::simulation::thermalConvection
