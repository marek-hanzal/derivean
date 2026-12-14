#include "SimulationTestSupport.hpp"
#include "hydrostatic-reference/OutwardIntegration.hpp"
#include <utility>

namespace derivean::simulation::test {
int runHydrostaticReferenceTests() {
    using namespace hydrostaticReference;
    int failures = 0;
    constexpr double innerDensity = 8000;
    constexpr double outerDensity = 4000;
    constexpr double halfMass = massKilograms / 2;
    const auto result = shoot(
        0.5, 256,
        [](double) {
            return std::pair{1 / innerDensity, 3.e5};
        },
        [](double) {
            return std::pair{1 / outerDensity, -1.e5};
        });

    // Integrate m(r) = coefficient * r^3 + excessMass in the envelope (docs/hydrostatic-reference.md).
    const double coefficient = areaFactor * outerDensity / 3;
    const double excessMass = halfMass * (1 - outerDensity / innerDensity);
    const double boundary = std::cbrt(3 * halfMass / (areaFactor * innerDensity));
    const double radius = std::cbrt((massKilograms - excessMass) / coefficient);
    const double radialIntegral = (radius * radius - boundary * boundary) / 2;
    const double pressure =
        gravityConstant * outerDensity * (coefficient * radialIntegral + excessMass * (1 / boundary - 1 / radius));
    const double centralPressure = pressure + gravityConstant * innerDensity * halfMass / (2 * boundary);
    const double gravitationalEnergy =
        -3 * gravityConstant * halfMass * halfMass / (5 * boundary) -
        areaFactor * gravityConstant * outerDensity *
            (coefficient * (std::pow(radius, 5) - std::pow(boundary, 5)) / 5 + excessMass * radialIntegral);

    constexpr const char* inputs = "Reference, 5e21 kg each at 8000 and 4000 kg/m^3, 256 steps per region";
    constexpr double relativeTolerance = 1.e-8;
    requireSimulationNear(failures, inputs, result.surface.pressurePascals, 0, 1.e-4, "Pa");
    requireSimulationNear(failures, inputs, result.interiorRadiusMeters, boundary, 1.e-12 * boundary, "m");
    requireSimulationNear(failures, inputs, result.surface.reducedRadiusMeters, radius, relativeTolerance * radius,
                          "m");
    requireSimulationNear(failures, inputs, result.interiorPressurePascals, pressure, relativeTolerance * pressure,
                          "Pa");
    requireSimulationNear(failures, inputs, result.centralPressurePascals, centralPressure,
                          relativeTolerance * centralPressure, "Pa");
    requireSimulationNear(failures, inputs, result.surface.gravitationalEnergyJoules, gravitationalEnergy,
                          -relativeTolerance * gravitationalEnergy, "J");
    requireSimulationNear(failures, inputs, result.surface.internalEnergyJoules, massKilograms * 1.e5,
                          massKilograms * 1.e-7, "J");
    return failures;
}
} // namespace derivean::simulation::test
