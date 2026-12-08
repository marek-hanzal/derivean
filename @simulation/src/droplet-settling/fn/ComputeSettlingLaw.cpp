#include "droplet-settling/fn/ComputeSettlingLaw.hpp"

#include <cmath>

namespace derivean::simulation::dropletSettling {

SettlingLaw computeSettlingLaw(const LiquidSettlingProperties& properties, double gravityMetersPerSecondSquared) noexcept {
    const double submergedDensityRatio =
        (properties.dispersedDensityKilogramsPerCubicMeter - properties.carrierDensityKilogramsPerCubicMeter) /
        properties.carrierDensityKilogramsPerCubicMeter;
    const double kinematicViscosity = properties.carrierDynamicViscosityPascalSeconds /
        properties.carrierDensityKilogramsPerCubicMeter;
    const double diameterMeters = properties.dropletDiameterMeters;
    const double buoyancyTimesDiameterSquared = std::abs(submergedDensityRatio) * gravityMetersPerSecondSquared *
        diameterMeters * diameterMeters;
    // Ferguson and Church (2004), Eq. 4, coefficients for smooth spheres. See docs/credits.md.
    constexpr double viscousDragCoefficient = 18.0;
    constexpr double inertialDragCoefficient = 0.4;
    const double speed = buoyancyTimesDiameterSquared / (viscousDragCoefficient * kinematicViscosity +
        std::sqrt(0.75 * inertialDragCoefficient * buoyancyTimesDiameterSquared * diameterMeters));
    const double reynoldsNumber = speed * diameterMeters / kinematicViscosity;
    // Garside and Al-Dibouni (1977), Reynolds-dependent hindered-settling exponent.
    const double reynoldsWeight = 0.1 * std::pow(reynoldsNumber, 0.9);
    const double hindranceExponent = (5.1 + 2.7 * reynoldsWeight) / (1.0 + reynoldsWeight);
    return {std::copysign(speed, submergedDensityRatio), hindranceExponent};
}

} // namespace derivean::simulation::dropletSettling
