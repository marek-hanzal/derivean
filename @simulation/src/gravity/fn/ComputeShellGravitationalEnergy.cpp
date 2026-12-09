#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <numbers>

namespace derivean::simulation::gravity {

double computeShellGravitationalEnergyJoules(
    double innerRadiusMeters,
    double outerRadiusMeters,
    double densityKilogramsPerCubicMeter,
    double enclosedMassAtInnerRadiusKilograms
) noexcept {
    // Integrate -4 pi G density M(r) r dr with the exact enclosed mass of a uniform shell.
    const double width = outerRadiusMeters - innerRadiusMeters;
    const double widthSquared = width * width;
    const double innerSquared = innerRadiusMeters * innerRadiusMeters;
    const double radiusSquaredIntegral = width * (outerRadiusMeters + innerRadiusMeters) / 2.0;
    // Integrate (r^3 - innerRadius^3) r using the distance from the lower face.
    const double selfMassIntegral = widthSquared * (1.5 * innerSquared * innerRadiusMeters +
        width * (2.0 * innerSquared + width * (innerRadiusMeters + width / 5.0)));
    constexpr double solidAngle = 4.0 * std::numbers::pi;
    return -solidAngle * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * densityKilogramsPerCubicMeter *
        (enclosedMassAtInnerRadiusKilograms * radiusSquaredIntegral +
            (solidAngle / 3.0) * densityKilogramsPerCubicMeter * selfMassIntegral);
}

} // namespace derivean::simulation::gravity
