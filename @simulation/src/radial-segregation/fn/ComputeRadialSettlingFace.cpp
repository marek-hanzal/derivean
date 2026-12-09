#include "radial-segregation/fn/ComputeRadialSettlingFace.hpp"

#include "droplet-settling/fn/ComputeSettlingFlux.hpp"
#include "droplet-settling/fn/ComputeSettlingLaw.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::radialSegregation {

RadialSettlingFace computeRadialSettlingFace(
    const dropletSettling::LiquidSettlingProperties& material, double radiusMeters, double enclosedMassKilograms,
    double outerVolumeFraction, double innerVolumeFraction
) noexcept {
    const double radiusSquared = radiusMeters * radiusMeters;
    const double acceleration = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        enclosedMassKilograms / radiusSquared;
    const auto settling = dropletSettling::computeSettlingLaw(material, acceleration);
    const double area = 4.0 * std::numbers::pi * radiusSquared;
    return {
        area * dropletSettling::computeInwardSettlingFluxMetersPerSecond(outerVolumeFraction, innerVolumeFraction, settling),
        area * std::abs(settling.inwardTerminalSpeedMetersPerSecond),
    };
}

} // namespace derivean::simulation::radialSegregation
