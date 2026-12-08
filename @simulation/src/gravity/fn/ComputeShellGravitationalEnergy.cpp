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
    const double innerSquared = innerRadiusMeters * innerRadiusMeters;
    const double outerSquared = outerRadiusMeters * outerRadiusMeters;
    const double innerCubed = innerSquared * innerRadiusMeters;
    const double outerCubed = outerSquared * outerRadiusMeters;
    const double radiusSquaredIntegral = (outerRadiusMeters - innerRadiusMeters) * (outerRadiusMeters + innerRadiusMeters) / 2.0;
    const double selfMassIntegral = (outerSquared * outerCubed - innerSquared * innerCubed) / 5.0 -
        innerCubed * radiusSquaredIntegral;
    constexpr double solidAngle = 4.0 * std::numbers::pi;
    return -solidAngle * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * densityKilogramsPerCubicMeter *
        (enclosedMassAtInnerRadiusKilograms * radiusSquaredIntegral +
            (solidAngle / 3.0) * densityKilogramsPerCubicMeter * selfMassIntegral);
}

} // namespace derivean::simulation::gravity
