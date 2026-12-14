#include "SimulationTestSupport.hpp"
#include "hydrostatic-analytical/ControlSolution.hpp"
#include "hydrostatic-analytical/ExactSphere.hpp"
#include <numeric>

namespace derivean::simulation::test {
namespace hydrostaticAnalytical {
namespace {
void checkProfile(int& failures, const hydrostatic::RadialSolution& solution, Control control, double massKilograms,
                  const std::string& inputs) {
    const auto exact = exactSphere(control, massKilograms);
    const bool uniform = control == Control::incompressible;
    // At 256 boundary-refined shells the target is two parts in ten thousand of the continuum scales.
    const double tolerance = uniform ? 1.e-12 : 2.e-4;
    requireSimulationNear(failures, inputs.c_str(), solution.massKilograms, massKilograms, 1.e-14 * massKilograms,
                          "kg");
    requireSimulationNear(failures, inputs.c_str(), solution.radiusMeters, exact.radiusMeters,
                          tolerance * exact.radiusMeters, "m");
    requireSimulationNear(failures, inputs.c_str(), solution.centralPressurePascals, exact.centralPressurePascals,
                          tolerance * exact.centralPressurePascals, "Pa");
    requireSimulationNear(failures, inputs.c_str(), solution.gravitationalEnergyJoules, exact.gravitationalEnergyJoules,
                          -tolerance * exact.gravitationalEnergyJoules, "J");
    requireSimulationNear(failures, inputs.c_str(), solution.internalEnergyJoules, exact.internalEnergyJoules,
                          uniform ? 1.e-12 : tolerance * exact.internalEnergyJoules, "J");
    const auto& first = solution.shells.front();
    const auto& last = solution.shells.back();
    requireSimulationCondition(failures,
                               first.innerRadiusMeters == 0 && first.innerMassFraction == 0 &&
                                   first.innerPressurePascals == solution.centralPressurePascals &&
                                   last.outerRadiusMeters == solution.radiusMeters && last.outerMassFraction == 1 &&
                                   last.outerPressurePascals == 0 && last.pressurePascals > 0,
                               (inputs + " center, last material sample and free face").c_str());
    const double centralDensity =
        uniform ? first.components.at(0).kilograms / first.volumeCubicMeters
                : std::sqrt(solution.centralPressurePascals / pressureCoefficientPascalMetersToSixthPerKilogramSquared);
    requireSimulationNear(failures, inputs.c_str(), centralDensity, exact.densityKilogramsPerCubicMeter,
                          tolerance * exact.densityKilogramsPerCubicMeter, "kg/m^3");

    double enclosed = 0;
    for (const auto& shell : solution.shells) {
        const auto mass = shell.components.at(0).kilograms;
        const auto checkLocation = [&](double radius, double measuredMass, double pressure, bool midpoint) {
            const double fraction = radius / exact.radiusMeters;
            const double angle = std::numbers::pi * fraction;
            const double densityRatio = uniform ? 1 : std::sin(angle) / angle;
            const double expectedFraction = uniform ? fraction * fraction * fraction
                                                    : (std::sin(angle) - angle * std::cos(angle)) / std::numbers::pi;
            const double pressureRatio = uniform ? 1 - fraction * fraction : densityRatio * densityRatio;
            const auto context = std::format("{} at {} m", inputs, radius);
            requireSimulationNear(failures, context.c_str(), measuredMass, massKilograms * expectedFraction,
                                  tolerance * massKilograms, "kg");
            requireSimulationNear(failures, context.c_str(), pressure, exact.centralPressurePascals * pressureRatio,
                                  tolerance * exact.centralPressurePascals, "Pa");
            if (midpoint) {
                requireSimulationNear(failures, context.c_str(), mass / shell.volumeCubicMeters,
                                      exact.densityKilogramsPerCubicMeter * densityRatio,
                                      tolerance * exact.densityKilogramsPerCubicMeter, "kg/m^3");
            }
        };
        const double middleRadius =
            std::cbrt(std::midpoint(std::pow(shell.innerRadiusMeters, 3), std::pow(shell.outerRadiusMeters, 3)));
        checkLocation(middleRadius, enclosed + mass / 2, shell.pressurePascals, true);
        enclosed += mass;
        checkLocation(shell.outerRadiusMeters, enclosed, shell.outerPressurePascals, false);
    }
}

void checkControl(int& failures, Control control) {
    const bool uniform = control == Control::incompressible;
    const auto name = uniform ? "uniform" : "polytrope";
    const std::size_t count = uniform ? 8 : 256;
    const double estimate = uniform ? 1.e9 : 5.e8;
    const auto baseline = controlSolution(controlInput(control, count, 1.e22, estimate));
    checkProfile(failures, baseline, control, 1.e22, std::format("{} 1e22 kg, {} shells", name, count));
    const double increased = uniform ? 8.e22 : 2.e22;
    const auto scaled = controlSolution(controlInput(control, count, increased, estimate));
    checkProfile(failures, scaled, control, increased, std::format("{} {} kg, {} shells", name, increased, count));
    requireSimulationNear(failures, name, scaled.radiusMeters / baseline.radiusMeters, uniform ? 2 : 1, 1.e-10,
                          "ratio");
    requireSimulationNear(failures, name, scaled.centralPressurePascals / baseline.centralPressurePascals, 4, 4.e-10,
                          "ratio");
    if (!uniform) {
        const auto density = [](const auto& body) {
            const auto& shell = body.shells.front();
            return shell.components.at(0).kilograms / shell.volumeCubicMeters;
        };
        requireSimulationNear(failures, "Double mass, first finite density", density(scaled) / density(baseline), 2,
                              2.e-10, "ratio");
    }
    for (const double initial : {0.2 * estimate, 5 * estimate}) {
        const auto other = controlSolution(controlInput(control, count, 1.e22, initial));
        const auto context = std::format("{} 1e22 kg, {} shells, initial {} Pa", name, count, initial);
        requireSimulationNear(failures, context.c_str(), other.radiusMeters, baseline.radiusMeters,
                              1.e-10 * baseline.radiusMeters, "m");
        requireSimulationNear(failures, context.c_str(), other.centralPressurePascals, baseline.centralPressurePascals,
                              1.e-10 * baseline.centralPressurePascals, "Pa");
        if (currentTest.verbose) {
            std::printf("%s | %zu iterations, R %.12g m, central pressure %.12g Pa\n", context.c_str(),
                        other.diagnostics.iterations, other.radiusMeters, other.centralPressurePascals);
        }
    }
}

void checkUniformBoundary(int& failures) {
    auto input = controlInput(Control::incompressible, 1);
    checkProfile(failures, controlSolution(input), Control::incompressible, 1.e22, "uniform 1e22 kg, single shell");
    input.layers.push_back(input.layers.front());
    input.layers.front().outerMassFraction = 0.125;
    const auto result = controlSolution(std::move(input));
    const auto& boundary = result.shells.front();
    constexpr const char* inputs = "uniform 1e22 kg, q=1/8";
    requireSimulationNear(failures, inputs, boundary.outerRadiusMeters, result.radiusMeters / 2, 1.e-6, "m");
    requireSimulationNear(failures, inputs, boundary.components.at(0).kilograms, 1.e22 / 8, 1.e7, "kg");
    requireSimulationNear(failures, inputs, boundary.outerPressurePascals, 0.75 * result.centralPressurePascals, 0.002,
                          "Pa");
}
} // namespace
} // namespace hydrostaticAnalytical

int runHydrostaticAnalyticalTests() {
    using namespace hydrostaticAnalytical;
    int failures = 0;
    checkUniformBoundary(failures);
    checkControl(failures, Control::incompressible);
    checkControl(failures, Control::polytrope);
    return failures;
}
} // namespace derivean::simulation::test
