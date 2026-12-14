#pragma once
#include "SimulationTestSupport.hpp"
#include "hydrostatic-analytical/ControlSolution.hpp"
#include "hydrostatic-thermal/ThermalInput.hpp"
#include <numbers>

namespace derivean::simulation::test::hydrostaticReference {
inline double shellDensity(const hydrostatic::RadialShell& shell) {
    double mass = 0;
    for (const auto& component : shell.components) {
        mass += component.kilograms;
    }
    return mass / shell.volumeCubicMeters;
}

inline void compareProfile(int& failures, Profile profile, const hydrostatic::RadialSolution& solution,
                           const ShootingResult& reference) {
    const auto count = solution.shells.size();
    const auto& inner = solution.shells.at(count / 2 - 1);
    const auto& outer = solution.shells.at(count / 2);
    const double centralDensity = shellDensity(solution.shells.front());
    const auto inputs = std::format("1e22 kg, {} K, {} shells, interior q={}", temperatureKelvin(profile), count,
                                    interiorMassFraction(profile));
    // Midpoint quadrature is second order in smooth regions. An adjacent cell is one half-width from a jump.
    const double spacing = 4. / static_cast<double>(count);
    const double square = spacing * spacing;
    const auto check = [&](const char* name, double actual, double expected, double tolerance, const char* unit) {
        requireSimulationNear(failures, (inputs + " " + name).c_str(), actual, expected, tolerance * std::abs(expected),
                              unit);
    };
    check("radius", solution.radiusMeters, reference.surface.reducedRadiusMeters, 2.e-4 * square, "m");
    check("central pressure", solution.centralPressurePascals, reference.centralPressurePascals, 6.e-3 * square, "Pa");
    check("first density", centralDensity, reference.centralDensityKilogramsPerCubicMeter, 6.e-3 * square, "kg/m^3");
    check("interior radius", inner.outerRadiusMeters, reference.interiorRadiusMeters, 2.e-4 * square, "m");
    check("interior pressure", inner.outerPressurePascals, reference.interiorPressurePascals, 6.e-3 * square, "Pa");
    check("inner density", shellDensity(inner), reference.interiorDensityKilogramsPerCubicMeter, 0.02 * spacing,
          "kg/m^3");
    check("outer density", shellDensity(outer), reference.exteriorDensityKilogramsPerCubicMeter, 0.02 * spacing,
          "kg/m^3");
    check("internal energy", solution.internalEnergyJoules, reference.surface.internalEnergyJoules, 1.e-3 * square,
          "J");
    check("gravitational energy", solution.gravitationalEnergyJoules, reference.surface.gravitationalEnergyJoules,
          1.e-3 * square, "J");
    check("volume", solution.volumeCubicMeters,
          4 * std::numbers::pi / 3 * std::pow(reference.surface.reducedRadiusMeters, 3), 7.e-4 * square, "m^3");
    requireSimulationNear(failures, inputs.c_str(), inner.outerMassFraction, interiorMassFraction(profile), 1.e-14,
                          "q");
    requireSimulationCondition(failures,
                               inner.outerMassFraction == outer.innerMassFraction &&
                                   inner.outerPressurePascals == outer.innerPressurePascals &&
                                   inner.outerRadiusMeters == outer.innerRadiusMeters,
                               (inputs + " matching mass, pressure and radius at the shared face").c_str());
    if (currentTest.verbose) {
        std::printf("%s | %zu iterations, R %.11g m, central %.11g Pa, first %.11g kg/m^3, last %.11g Pa\n",
                    inputs.c_str(), solution.diagnostics.iterations, solution.radiusMeters,
                    solution.centralPressurePascals, centralDensity, solution.shells.back().pressurePascals);
    }
}

inline void checkHeating(int& failures, const hydrostatic::RadialSolution& solid,
                         const hydrostatic::RadialSolution& liquid, const ShootingResult& cold,
                         const ShootingResult& hot) {
    const auto count = solid.shells.size();
    const double square = std::pow(4. / static_cast<double>(count), 2);
    const auto inputs = std::format("Heating 1e22 kg Fe, 1500 to 2400 K, {} shells", count);
    const auto change = [&](double measured, double expected, double tolerance, const char* unit) {
        requireSimulationNear(failures, inputs.c_str(), measured, expected, tolerance * square * std::abs(expected),
                              unit);
    };
    change(liquid.radiusMeters - solid.radiusMeters, hot.surface.reducedRadiusMeters - cold.surface.reducedRadiusMeters,
           1.e-3, "m");
    change(liquid.centralPressurePascals - solid.centralPressurePascals,
           hot.centralPressurePascals - cold.centralPressurePascals, 6.e-3, "Pa");
    change(shellDensity(liquid.shells.front()) - shellDensity(solid.shells.front()),
           hot.centralDensityKilogramsPerCubicMeter - cold.centralDensityKilogramsPerCubicMeter, 6.e-3, "kg/m^3");
}
} // namespace derivean::simulation::test::hydrostaticReference
