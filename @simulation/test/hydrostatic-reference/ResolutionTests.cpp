#include "hydrostatic-analytical/ExactSphere.hpp"
#include "hydrostatic-reference/ReferenceStudy.hpp"
#include "hydrostatic-thermal/ThermalComparison.hpp"
#include <chrono>

namespace derivean::simulation::test::hydrostaticReference {
namespace {
hydrostatic::RadialSolution measuredSolve(hydrostatic::RadialInput input) {
    const auto start = std::chrono::steady_clock::now();
    auto result = controlSolution(std::move(input));
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start);
    if (currentTest.verbose) {
        std::printf("%zu shells, %zu iterations, %.4f ms\n", result.shells.size(), result.diagnostics.iterations,
                    elapsed.count());
    }
    return result;
}

void studyPolytrope(int& failures) {
    constexpr auto control = hydrostaticAnalytical::Control::polytrope;
    const auto exact = hydrostaticAnalytical::exactSphere(control, massKilograms);
    double previousRadiusError = 1;
    double previousPressureError = 1;
    for (const auto count : {16U, 64U, 256U, 1024U}) {
        const auto result = measuredSolve(hydrostaticAnalytical::controlInput(control, count, massKilograms, 5.e8));
        const double radiusError = result.radiusMeters / exact.radiusMeters - 1;
        const double pressureError = result.centralPressurePascals / exact.centralPressurePascals - 1;
        if (currentTest.verbose) {
            std::printf("polytrope R %.12g m, central %.12g Pa, relative errors %+.8g %+.8g\n", result.radiusMeters,
                        result.centralPressurePascals, radiusError, pressureError);
        }
        const auto context = std::format("polytrope {} shells, 5e8 Pa estimate", count);
        requireSimulationNear(failures, context.c_str(), result.radiusMeters, exact.radiusMeters,
                              previousRadiusError / 4 * exact.radiusMeters, "m");
        requireSimulationNear(failures, context.c_str(), result.centralPressurePascals, exact.centralPressurePascals,
                              previousPressureError / 4 * exact.centralPressurePascals, "Pa");
        previousRadiusError = std::abs(radiusError);
        previousPressureError = std::abs(pressureError);
    }
}

void studyThermal(int& failures) {
    const auto cold = studyReference(failures, Profile::solidIron);
    const auto hot = studyReference(failures, Profile::liquidIron);
    const auto composite = studyReference(failures, Profile::layered);
    double previousRadiusError = 0;
    double previousPressureError = 0;
    double previousDensityError = 0;
    for (const auto count : {4U, 16U, 64U, 256U}) {
        const auto study = [&](Profile profile, const ShootingResult& reference) {
            auto result = measuredSolve(thermalInput(profile, count));
            compareProfile(failures, profile, result, reference);
            return result;
        };
        const auto solid = study(Profile::solidIron, cold);
        const auto liquid = study(Profile::liquidIron, hot);
        checkHeating(failures, solid, liquid, cold, hot);
        // A shrinking tolerance alone permits a regression after an unusually accurate coarse result.
        const auto refine = [&](double measured, double expected, double& previousError, const char* unit) {
            if (count > 4) {
                const auto context = std::format("Fe response from {} to {} shells, 1500 to 2400 K", count / 4, count);
                requireSimulationNear(failures, context.c_str(), measured, expected, previousError / 4, unit);
            }
            previousError = std::abs(measured - expected);
        };
        refine(liquid.radiusMeters - solid.radiusMeters,
               hot.surface.reducedRadiusMeters - cold.surface.reducedRadiusMeters, previousRadiusError, "m");
        refine(liquid.centralPressurePascals - solid.centralPressurePascals,
               hot.centralPressurePascals - cold.centralPressurePascals, previousPressureError, "Pa");
        refine(shellDensity(liquid.shells.front()) - shellDensity(solid.shells.front()),
               hot.centralDensityKilogramsPerCubicMeter - cold.centralDensityKilogramsPerCubicMeter,
               previousDensityError, "kg/m^3");
        study(Profile::layered, composite);
    }
}
} // namespace
} // namespace derivean::simulation::test::hydrostaticReference

namespace derivean::simulation::test {
int runHydrostaticResolutionTests() {
    int failures = 0;
    hydrostaticReference::studyPolytrope(failures);
    hydrostaticReference::studyThermal(failures);
    return failures;
}
} // namespace derivean::simulation::test
