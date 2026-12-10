#include "thermal-convection/fn/ComputeConvectiveDiffusivity.hpp"

#include <cmath>

namespace derivean::simulation::thermalConvection {

namespace {

// Krieger–Dougherty's intrinsic viscosity of dilute rigid spheres.
constexpr double sphereIntrinsicViscosity = 2.5;
// Bower et al. (2018), equations 5–8. The velocity branches meet at this Reynolds number.
constexpr double criticalReynoldsNumber = 9.0 / 8.0;

} // namespace

double computeConvectiveDiffusivitySquareMetersPerSecond(double inwardTemperatureGradientKelvinPerMeter,
                                                         double mixingLengthMeters,
                                                         double gravityMetersPerSecondSquared,
                                                         double densityKilogramsPerCubicMeter, double solidFraction,
                                                         const ThermalConvectionProperties& properties) noexcept {
    if (inwardTemperatureGradientKelvinPerMeter <= 0.0) {
        return 0.0;
    }
    return computeBuoyantDiffusivitySquareMetersPerSecond(
        properties.volumetricThermalExpansionPerKelvin * gravityMetersPerSecondSquared *
            inwardTemperatureGradientKelvinPerMeter,
        mixingLengthMeters, densityKilogramsPerCubicMeter, solidFraction, properties);
}

double computeBuoyantDiffusivitySquareMetersPerSecond(double buoyancyGradientPerSecondSquared,
                                                      double mixingLengthMeters, double densityKilogramsPerCubicMeter,
                                                      double solidFraction,
                                                      const ThermalConvectionProperties& properties) noexcept {
    if (buoyancyGradientPerSecondSquared <= 0.0 || mixingLengthMeters <= 0.0 ||
        solidFraction >= properties.maximumMobileSolidFraction) {
        return 0.0;
    }
    double inverseRelativeViscosity = 1.0;
    if (solidFraction != 0.0) {
        const double fraction = 1.0 - solidFraction / properties.maximumMobileSolidFraction;
        const double exponent = sphereIntrinsicViscosity * properties.maximumMobileSolidFraction;
        inverseRelativeViscosity = exponent == 1.5 ? fraction * std::sqrt(fraction) : std::pow(fraction, exponent);
    }
    const double inverseKinematicViscosity =
        densityKilogramsPerCubicMeter * inverseRelativeViscosity / properties.meltDynamicViscosityPascalSeconds;
    const double mixingLengthSquared = mixingLengthMeters * mixingLengthMeters;
    const double viscousDiffusivity =
        buoyancyGradientPerSecondSquared * mixingLengthSquared * mixingLengthSquared * inverseKinematicViscosity / 18.0;
    const double reynoldsNumber = viscousDiffusivity * inverseKinematicViscosity;
    if (reynoldsNumber <= criticalReynoldsNumber) {
        return viscousDiffusivity;
    }
    return mixingLengthSquared * std::sqrt(buoyancyGradientPerSecondSquared / 16.0);
}

} // namespace derivean::simulation::thermalConvection
