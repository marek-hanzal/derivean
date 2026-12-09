#include "RadialSegregationTests.hpp"

#include "droplet-settling/fn/ComputeSettlingFlux.hpp"
#include "droplet-settling/fn/ComputeSettlingLaw.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "radial-segregation/fn/EvaluateRadialSegregation.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>
#include <utility>

namespace derivean::simulation::test {

int runRadialSegregationTests() {
    using namespace radialSegregation;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Radial segregation: %s\n", message);
        }
    };
    const auto relativeError = [](double actual, double expected) { return std::abs(actual / expected - 1.0); };
    constexpr double oneHundredDays = 100.0 * 86400.0;
    constexpr auto configuration = referenceRadialSegregation;
    auto smallDrops = configuration.material;
    smallDrops.dropletDiameterMeters = 1.0e-8;
    constexpr double testGravity = 10.0;
    const double stokesSpeed = (smallDrops.dispersedDensityKilogramsPerCubicMeter - smallDrops.carrierDensityKilogramsPerCubicMeter) *
        testGravity * smallDrops.dropletDiameterMeters * smallDrops.dropletDiameterMeters /
        (18.0 * smallDrops.carrierDynamicViscosityPascalSeconds);
    expect(relativeError(dropletSettling::computeSettlingLaw(smallDrops, testGravity).inwardTerminalSpeedMetersPerSecond,
        stokesSpeed) < 1.0e-8, "the dilute terminal-speed model recovers the Stokes limit");
    const auto law = dropletSettling::computeSettlingLaw(configuration.material, testGravity);
    expect(dropletSettling::computeInwardSettlingFluxMetersPerSecond(0.0, 0.1, law) == 0.0 &&
        dropletSettling::computeInwardSettlingFluxMetersPerSecond(0.1, 1.0, law) == 0.0 &&
        dropletSettling::computeInwardSettlingFluxMetersPerSecond(0.1, 0.1, law) > 0.0,
        "an empty donor or a full receiver stops the interface flux");

    const auto uniform = evaluateRadialSegregation(configuration, oneHundredDays);
    const auto seeded = evaluateRadialSegregation(configuration, oneHundredDays, referenceCompositionSeed);
    const auto replay = evaluateRadialSegregation(configuration, oneHundredDays, referenceCompositionSeed);
    const auto otherSeed = evaluateRadialSegregation(configuration, 0.0, referenceCompositionSeed + 1U);
    auto refinedConfiguration = configuration;
    refinedConfiguration.shellCount *= 2U;
    const auto refined = evaluateRadialSegregation(refinedConfiguration, oneHundredDays);
    if (!uniform || !seeded || !replay || !otherSeed || !refined) {
        expect(false, "all reference runs reach their requested age");
        return failures;
    }
    expect(seeded->initialDispersedVolumeFractions == replay->initialDispersedVolumeFractions &&
        seeded->dispersedVolumeFractions == replay->dispersedVolumeFractions &&
        seeded->initialDispersedVolumeFractions != otherSeed->initialDispersedVolumeFractions,
        "seed reproducibly assigns the initial profile and a different seed changes the assignment");

    const double radius = configuration.radiusMeters;
    const double sphereVolume = 4.0 * std::numbers::pi / 3.0 * radius * radius * radius;
    const double initialIronMass = configuration.dispersedVolumeFraction * sphereVolume *
        configuration.material.dispersedDensityKilogramsPerCubicMeter;
    const double initialSilicateMass = (1.0 - configuration.dispersedVolumeFraction) * sphereVolume *
        configuration.material.carrierDensityKilogramsPerCubicMeter;
    const double totalMass = initialIronMass + initialSilicateMass;
    const double analyticUniformGravity = -0.6 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        totalMass * totalMass / radius;
    expect(relativeError(uniform->initialGravitationalEnergyJoules, analyticUniformGravity) < 2.0e-13 &&
        relativeError(uniform->initialMeanDispersedRadiusMeters, 0.75 * radius) < 2.0e-13,
        "initial gravity energy and mean radius match the independent homogeneous sphere formulas");
    for (const auto* result : {&*uniform, &*seeded}) {
        expect(relativeError(result->dispersedMassKilograms, initialIronMass) < 2.0e-13 &&
            relativeError(result->carrierMassKilograms, initialSilicateMass) < 2.0e-13,
            "both runs conserve the same prescribed stock for both constituents");
        expect(result->meanDispersedRadiusMeters < result->initialMeanDispersedRadiusMeters &&
            result->gravitationalEnergyJoules < result->initialGravitationalEnergyJoules &&
            result->dissipatedHeatJoules > 0.0 &&
            relativeError(result->gravitationalEnergyJoules + result->dissipatedHeatJoules,
                result->initialGravitationalEnergyJoules) < 2.0e-13,
            "dense droplets move inward and gravitational energy is converted to heat");
    }
    expect(std::abs(uniform->meanDispersedRadiusMeters - refined->meanDispersedRadiusMeters) < 1000.0,
        "doubling equal-volume shells changes the hundred-day mean radius by less than one kilometre");

    auto neutralConfiguration = configuration;
    neutralConfiguration.material.dispersedDensityKilogramsPerCubicMeter = neutralConfiguration.material.carrierDensityKilogramsPerCubicMeter;
    const auto neutral = evaluateRadialSegregation(neutralConfiguration, oneHundredDays, referenceCompositionSeed);
    expect(neutral && neutral->initialDispersedVolumeFractions == neutral->dispersedVolumeFractions && neutral->dissipatedHeatJoules == 0.0,
        "neutral buoyancy leaves a non-uniform initial profile unchanged");
    auto floatingConfiguration = configuration;
    std::swap(floatingConfiguration.material.dispersedDensityKilogramsPerCubicMeter,
        floatingConfiguration.material.carrierDensityKilogramsPerCubicMeter);
    const auto floating = evaluateRadialSegregation(floatingConfiguration, oneHundredDays);
    expect(floating && floating->meanDispersedRadiusMeters > floating->initialMeanDispersedRadiusMeters &&
        floating->dissipatedHeatJoules > 0.0, "reversing the density contrast makes droplets rise instead");
    return failures;
}

} // namespace derivean::simulation::test
