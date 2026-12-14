#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-analytical/ControlMaterial.hpp"
#include <numbers>

namespace derivean::simulation::test::hydrostaticAnalytical {
struct ExactSphere {
    double radiusMeters;
    double densityKilogramsPerCubicMeter;
    double centralPressurePascals;
    double gravitationalEnergyJoules;
    double internalEnergyJoules;
};

inline ExactSphere exactSphere(Control control, double massKilograms) {
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double energyLength = gravityConstant * massKilograms * massKilograms;
    if (control == Control::incompressible) {
        constexpr double density = uniformDensityKilogramsPerCubicMeter;
        const double radius = std::cbrt(3 * massKilograms / (4 * circle * density));
        return {radius, density, 2 * circle * gravityConstant * density * density * radius * radius / 3,
                -3 * energyLength / (5 * radius), 0};
    }
    // Chavanis D37-D39. Integrate the pressure and mass profiles for the two energies.
    constexpr double coefficient = pressureCoefficientPascalMetersToSixthPerKilogramSquared;
    const double radius = std::sqrt(circle * coefficient / (2 * gravityConstant));
    const double density = circle * massKilograms / (4 * radius * radius * radius);
    return {radius, density, coefficient * density * density, -3 * energyLength / (4 * radius),
            energyLength / (4 * radius)};
}
} // namespace derivean::simulation::test::hydrostaticAnalytical
