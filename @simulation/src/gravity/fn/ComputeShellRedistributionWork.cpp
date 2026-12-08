#include "gravity/fn/ComputeShellRedistributionWork.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <numbers>

namespace derivean::simulation::gravity {

double computeShellRedistributionWorkJoules(
    double innerRadiusMeters,
    double outerRadiusMeters,
    double meanDensityKilogramsPerCubicMeter,
    double densityChangeKilogramsPerCubicMeter,
    double meanEnclosedMassAtInnerRadiusKilograms,
    double enclosedMassChangeAtInnerRadiusKilograms
) noexcept {
    constexpr double sphereVolumeScale = 4.0 * std::numbers::pi / 3.0;
    const double meanShellMassScale = sphereVolumeScale * meanDensityKilogramsPerCubicMeter;
    const double changedShellMassScale = sphereVolumeScale * densityChangeKilogramsPerCubicMeter;
    const double width = outerRadiusMeters - innerRadiusMeters;
    const double widthSquared = width * width;
    const double innerSquared = innerRadiusMeters * innerRadiusMeters;
    const double constantContribution = innerRadiusMeters == 0.0 ? 0.0 :
        meanEnclosedMassAtInnerRadiusKilograms * enclosedMassChangeAtInnerRadiusKilograms *
        (width / (innerRadiusMeters * outerRadiusMeters));
    // Exact moments of (r^3 - innerRadius^3) / r^2 and its squared numerator.
    // Factoring the width avoids subtracting nearly equal powers in thin shells.
    const double linearMoment = widthSquared * (outerRadiusMeters + 2.0 * innerRadiusMeters) / (2.0 * outerRadiusMeters);
    const double quadraticMoment = widthSquared * width * (innerSquared * innerRadiusMeters / outerRadiusMeters +
        2.0 * innerSquared + innerRadiusMeters * width + widthSquared / 5.0);
    return newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        (constantContribution + linearMoment * (meanEnclosedMassAtInnerRadiusKilograms * changedShellMassScale +
            enclosedMassChangeAtInnerRadiusKilograms * meanShellMassScale) +
            quadraticMoment * meanShellMassScale * changedShellMassScale);
}

} // namespace derivean::simulation::gravity
