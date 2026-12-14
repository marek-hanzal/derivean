#include "initial-reference/InitialReferenceTests.hpp"
#include "SimulationTestSupport.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-reference/Compare.hpp"
#include "initial-reference/Point.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::test::initialReference {
namespace {
constexpr double pressureLimitPascals = 170.e9;

void uniformSphere(int& failures) {
    constexpr double mass = 1.e22;
    constexpr double density = 4000.;
    constexpr double specificEnergy = 1.e6;
    const double radius = std::cbrt(3 * mass / (4 * std::numbers::pi * density));
    const double central = 2 * std::numbers::pi * gravitation * density * density * radius * radius / 3;
    const double binding = -3 * gravitation * mass * mass / (5 * radius);
    constexpr auto label = "Uniform 1e22 kg, 4000 kg/m^3, 1 MJ/kg, 256 steps";
    const auto profile = integrate(central, std::array{0.}, 256, [&](double) {
        return std::pair{1 / density, specificEnergy};
    });
    requireSimulationNear(failures, label, profile.back().radiusMeters, radius, 1.e-12 * radius, "m");
    requireSimulationNear(failures, label, profile.back().massKilograms, mass, 1.e-12 * mass, "kg");
    requireSimulationNear(failures, label, profile.back().internalEnergyJoules, mass * specificEnergy,
                          1.e-12 * mass * specificEnergy, "J internal");
    requireSimulationNear(failures, label, profile.back().gravitationalEnergyJoules, binding, 2.e-8 * std::abs(binding),
                          "J gravitational");
}

void rejectedInput(int& failures, initialPlanet::Parameters parameters) {
    for (const auto count : {4U, 64U}) {
        const auto label = initialControls::describe(parameters, count);
        const auto result = hydrostatic::solveRadial(initialControls::prepareControl(parameters, count));
        if (result) {
            requireSimulationCondition(failures, false, (label + " unexpectedly accepted above S04 coverage").c_str());
            continue;
        }
        const auto& error = result.error();
        const auto& material = error.materialError;
        requireSimulationCondition(
            failures,
            error.failure == hydrostatic::RadialFailure::materialFailure && material &&
                material->failure == thermodynamics::ThermodynamicFailure::unsupportedState &&
                material->components.size() == 1 &&
                material->components.front() == thermodynamics::forsteriteComponent && error.innerMassFraction == 0 &&
                error.outerMassFraction == 1. / (count * count * count) &&
                error.pressurePascals > pressureLimitPascals && std::isnan(error.temperatureKelvin),
            (label + " | first unsupported trial | " + error.reason).c_str());
    }
}

void checkLimit(int& failures, const Path& path, initialPlanet::Parameters parameters) {
    const auto label =
        std::format("Fe={} potential={} K", parameters.ironMassFraction, parameters.potentialTemperatureKelvin);
    double previousMass = 0;
    for (const double central : {100.e9, 120.e9, 136.e9, 150.e9, 160.e9, pressureLimitPascals}) {
        const auto surface = fromCenter(path, central, 128).back();
        const auto inputs = std::format("{} central={} Pa, sampled {} kg below target {} kg", label, central,
                                        surface.massKilograms, parameters.massKilograms);
        requireSimulationCondition(
            failures, previousMass < surface.massKilograms && surface.massKilograms < parameters.massKilograms,
            inputs.c_str());
        previousMass = surface.massKilograms;
    }
    const auto refined = fromCenter(path, pressureLimitPascals, 256).back();
    requireSimulationNear(failures, label.c_str(), previousMass, refined.massKilograms, 3.e-7 * refined.massKilograms,
                          "kg at 170 GPa");
    requireSimulationCondition(failures, refined.massKilograms < parameters.massKilograms,
                               (label + " original mass exceeds the 170 GPa reference").c_str());
    rejectedInput(failures, parameters);
}

void checkResolution(int& failures, const Path& path, initialPlanet::Parameters parameters) {
    const auto label = std::format("{} kg Fe={} potential={} K", parameters.massKilograms, parameters.ironMassFraction,
                                   parameters.potentialTemperatureKelvin);
    const auto run = [&](unsigned resolution) {
        auto profile = matchMass(path, parameters.massKilograms, pressureLimitPascals, resolution);
        const auto& surface = profile.back();
        requireSimulationNear(failures, label.c_str(), surface.massKilograms, parameters.massKilograms,
                              1.e-11 * parameters.massKilograms, "kg");
        if (currentTest.verbose) {
            const auto center = occupiedPoint(path.isentrope, profile.front().pressurePascals);
            std::printf("%s reference %u | p %.14g Pa, T %.11g K, R %.12g m, U %.13g J, binding %.13g J\n",
                        label.c_str(), resolution, profile.front().pressurePascals, center.temperatureKelvin,
                        surface.radiusMeters, surface.internalEnergyJoules, surface.gravitationalEnergyJoules);
            for (const auto& section : profile) {
                if (std::ranges::find(path.breaksPascals, section.pressurePascals) != path.breaksPascals.end()) {
                    std::printf("  q %.12g p %.14g Pa radius %.12g m\n", section.massKilograms / surface.massKilograms,
                                section.pressurePascals, section.radiusMeters);
                }
            }
        }
        return profile;
    };
    const auto first = run(64);
    const auto coarse = run(128);
    const auto fine = run(256);
    const auto refine = [&](double low, double medium, double high, double tolerance, const char* unit) {
        requireSimulationNear(failures, label.c_str(), medium, high, std::min(tolerance, std::abs(low - medium) / 4),
                              unit);
    };
    refine(first.front().pressurePascals, coarse.front().pressurePascals, fine.front().pressurePascals, 3.e4, "Pa");
    refine(first.back().radiusMeters, coarse.back().radiusMeters, fine.back().radiusMeters, 1., "m");
    refine(first.back().internalEnergyJoules, coarse.back().internalEnergyJoules, fine.back().internalEnergyJoules,
           1.e-6 * std::abs(fine.back().internalEnergyJoules), "J internal");
    refine(first.back().gravitationalEnergyJoules, coarse.back().gravitationalEnergyJoules,
           fine.back().gravitationalEnergyJoules, 1.e-6 * std::abs(fine.back().gravitationalEnergyJoules),
           "J gravitational");
    compareRadial(failures, path, coarse, fine, parameters);
}
} // namespace
} // namespace derivean::simulation::test::initialReference

namespace derivean::simulation::test {
int runInitialReferenceTests() {
    int failures = 0;
    initialReference::uniformSphere(failures);
    const auto [baseline, richer, warmer, lighter] = initialControls::variants(initialPlanet::Parameters{});
    for (const auto parameters : {baseline, richer, warmer}) {
        const auto path = initialReference::pressurePath(parameters);
        initialReference::checkIsobars(failures, path);
        initialReference::checkResolution(failures, path, parameters);
        if (parameters == baseline) {
            initialReference::checkResolution(failures, path, lighter);
        }

        // At fixed composition and potential temperature the isentrope is independent of total mass.
        auto control = parameters;
        control.massKilograms = initialControls::original.massKilograms;
        initialReference::checkLimit(failures, path, control);
        control.massKilograms *= .88;
        initialReference::checkResolution(failures, path, control);
    }
    return failures;
}
} // namespace derivean::simulation::test
