#pragma once
#include "hydrostatic-analytical/ExactSphere.hpp"
#include "hydrostatic-reference/ReferenceStudy.hpp"
#include "hydrostatic-thermal/ThermalComparison.hpp"
#include <chrono>

namespace derivean::simulation::test::hydrostaticReference {
inline hydrostatic::RadialSolution measuredSolve(hydrostatic::RadialInput input) {
    const auto start = std::chrono::steady_clock::now();
    auto result = controlSolution(std::move(input));
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start);
    std::printf("%zu shells, %zu iterations, %.4f ms | ", result.shells.size(), result.diagnostics.iterations,
                elapsed.count());
    return result;
}

inline void studyPolytrope(int& failures) {
    constexpr auto control = hydrostaticAnalytical::Control::polytrope;
    const auto exact = hydrostaticAnalytical::exactSphere(control, massKilograms);
    double previousRadiusError = 1;
    double previousPressureError = 1;
    for (const auto count : {16U, 64U, 256U, 1024U}) {
        const auto result = measuredSolve(hydrostaticAnalytical::controlInput(control, count, massKilograms, 5.e8));
        const double radiusError = result.radiusMeters / exact.radiusMeters - 1;
        const double pressureError = result.centralPressurePascals / exact.centralPressurePascals - 1;
        std::printf("polytrope R %.12g m, central %.12g Pa, relative errors %+.8g %+.8g\n", result.radiusMeters,
                    result.centralPressurePascals, radiusError, pressureError);
        const auto context = std::format("polytrope {} shells, 5e8 Pa estimate", count);
        requireSimulationNear(failures, context.c_str(), result.radiusMeters, exact.radiusMeters,
                              previousRadiusError / 4 * exact.radiusMeters, "m");
        requireSimulationNear(failures, context.c_str(), result.centralPressurePascals, exact.centralPressurePascals,
                              previousPressureError / 4 * exact.centralPressurePascals, "Pa");
        previousRadiusError = std::abs(radiusError);
        previousPressureError = std::abs(pressureError);
    }
}

inline void studyThermal(int& failures) {
    const auto cold = integrateProfile(Profile::solidIron, 1024);
    const auto hot = integrateProfile(Profile::liquidIron, 1024);
    const auto composite = integrateProfile(Profile::layered, 1024);
    for (const auto count : {4U, 16U, 64U, 256U}) {
        const auto study = [&](Profile profile, const ShootingResult& reference) {
            auto result = measuredSolve(thermalInput(profile, count));
            compareProfile(failures, profile, result, reference);
            const auto& inner = result.shells.at(count / 2 - 1);
            const auto& outer = result.shells.at(count / 2);
            std::printf("%.0f K, q=%.3g | R %.12g m, central %.12g Pa, first %.12g kg/m^3, "
                        "interior %.12g m %.12g Pa, adjacent %.12g %.12g kg/m^3, last %.12g Pa, "
                        "volume %.12g m^3, internal %.12g J, gravitational %.12g J\n",
                        temperatureKelvin(profile), interiorMassFraction(profile), result.radiusMeters,
                        result.centralPressurePascals, shellDensity(result.shells.front()), inner.outerRadiusMeters,
                        inner.outerPressurePascals, shellDensity(inner), shellDensity(outer),
                        result.shells.back().pressurePascals, result.volumeCubicMeters, result.internalEnergyJoules,
                        result.gravitationalEnergyJoules);
            return result;
        };
        const auto solid = study(Profile::solidIron, cold);
        const auto liquid = study(Profile::liquidIron, hot);
        checkHeating(failures, solid, liquid, cold, hot);
        std::printf("Fe changes %+.12g m, %+.12g Pa, %+.12g kg/m^3\n", liquid.radiusMeters - solid.radiusMeters,
                    liquid.centralPressurePascals - solid.centralPressurePascals,
                    shellDensity(liquid.shells.front()) - shellDensity(solid.shells.front()));
        study(Profile::layered, composite);
    }
}
} // namespace derivean::simulation::test::hydrostaticReference

namespace derivean::simulation::test {
inline int runHydrostaticStudy() try {
    currentTest = {.executable = ".out/simulation/hydrostatic-study", .suiteName = "hydrostaticStudy"};
    int failures = 0;
    hydrostaticReference::studyReference(failures);
    hydrostaticReference::studyPolytrope(failures);
    hydrostaticReference::studyThermal(failures);
    std::printf("Hydrostatic study | %zu checks, %d failures\n", currentTest.checks, failures);
    return failures != 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "Hydrostatic study failed: %s\n", error.what());
    return 1;
}
} // namespace derivean::simulation::test
