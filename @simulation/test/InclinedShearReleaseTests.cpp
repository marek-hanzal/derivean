#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"
#include "inclined-shear-release/fn/CatchInclinedShearLoad.hpp"
#include "inclined-shear-release/fn/EvaluateInclinedShearRelease.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runInclinedShearReleaseTests() {
    using namespace inclinedShearRelease;
    using elastoplasticShear::measureElastoplasticShear;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Inclined shear release: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-12; };
    // A 300 N yield force at 0.2 m, with 5 m/s² parallel to the slope.
    constexpr InclinedShearConfiguration light{{2.0, 3.0, 1000.0, 100.0}, 15.0, 10.0, std::numbers::pi / 6.0};
    auto heavy = light;
    heavy.massKilograms = 120.0;
    const auto lightRelease = evaluateInclinedShearRelease(light, std::numbers::pi / 20.0);
    const auto lightCatch = lightRelease ? catchInclinedShearLoad(light, *lightRelease) : std::nullopt;
    check(lightRelease && near(lightRelease->gravityForceAlongSlopeNewtons, 75.0) && near(lightRelease->heightDropMeters, 0.025) &&
        near(lightRelease->speedAlongSlopeMetersPerSecond, 0.5) && near(lightRelease->gravityWorkJoules, 3.75) &&
        near(lightRelease->kineticEnergyJoules, 1.875) && near(lightRelease->layer.accumulatedBoundaryWorkJoules, 1.875) &&
        lightRelease->layer.plasticDisplacementMeters == 0.0 && lightCatch && lightCatch->heightDropMeters == 0.0 &&
        near(lightCatch->workReturnedToFixtureJoules, 3.75),
        "a sufficiently light release deforms elastically, and catching and unloading returns all the work");

    // Yield occurs at phase pi/3. At yield, m v² / 2 = 600 * 0.2 - 300 * 0.2 / 2 = 90 J.
    const double heavyFrequency = std::sqrt(12.5);
    const double yieldTime = std::numbers::pi / (3.0 * heavyFrequency);
    const double yieldSpeed = std::sqrt(1.5);
    constexpr double timeAfterYield = 0.2;
    constexpr double acceleration = (600.0 - 300.0) / 120.0;
    const double plasticTravel = yieldSpeed * timeAfterYield + 0.5 * acceleration * timeAfterYield * timeAfterYield;
    const auto heavyRelease = evaluateInclinedShearRelease(heavy, yieldTime + timeAfterYield);
    const auto heavyCatch = heavyRelease ? catchInclinedShearLoad(heavy, *heavyRelease) : std::nullopt;
    if (heavyRelease && heavyCatch) {
        const auto loaded = measureElastoplasticShear(heavy.layer, heavyRelease->layer);
        const auto unloaded = measureElastoplasticShear(heavy.layer, heavyCatch->layer);
        const auto recaught = catchInclinedShearLoad(heavy, *heavyCatch);
        check(loaded && near(heavyRelease->heightDropMeters, 0.5 * (0.2 + plasticTravel)) &&
            near(heavyRelease->speedAlongSlopeMetersPerSecond, yieldSpeed + acceleration * timeAfterYield) &&
            near(loaded->tangentialForceNewtons, 300.0) &&
            near(heavyRelease->layer.accumulatedPlasticWorkJoules, 300.0 * plasticTravel) &&
            near(heavyRelease->gravityWorkJoules, loaded->elasticEnergyJoules + heavyRelease->kineticEnergyJoules +
                heavyRelease->layer.accumulatedPlasticWorkJoules),
            "after yield the excess gravity load accelerates the mass and the work has independent elastic and plastic terms");
        check(unloaded && unloaded->tangentialForceNewtons == 0.0 && heavyCatch->kineticEnergyJoules == 0.0 &&
            near(heavyCatch->heightDropMeters, 0.5 * plasticTravel) &&
            near(heavyCatch->gravityWorkJoules, heavyCatch->workReturnedToFixtureJoules + heavyCatch->layer.accumulatedPlasticWorkJoules) &&
            recaught && near(recaught->workReturnedToFixtureJoules, heavyCatch->workReturnedToFixtureJoules),
            "unloading preserves the vertical component of the plastic offset and transfers the recovered work once");
    } else {
        check(false, "over-yield release and capture produce valid states");
    }

    auto transientYield = light;
    transientYield.massKilograms = 45.0;
    const auto transient = evaluateInclinedShearRelease(transientYield, 0.40);
    const auto pastTurningPoint = evaluateInclinedShearRelease(transientYield, 1.0);
    auto flat = light;
    flat.slopeRadians = 0.0;
    const auto flatRelease = evaluateInclinedShearRelease(flat, 1.0);
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(transient && transient->layer.plasticDisplacementMeters > 0.0 && !pastTurningPoint &&
        flatRelease && flatRelease->heightDropMeters == 0.0 && flatRelease->kineticEnergyJoules == 0.0 &&
        !evaluateInclinedShearRelease(light, invalid),
        "transient yield can occur below static yield under sudden loading; a flat plane stays still");

    if (heavyRelease) {
        auto invalidResponse = *heavyRelease;
        invalidResponse.layer.plasticDisplacementMeters = -0.5;
        check(!catchInclinedShearLoad(heavy, invalidResponse), "a downhill release cannot have a negative plastic offset");

        invalidResponse = *heavyRelease;
        invalidResponse.elapsedSeconds = invalid;
        check(!catchInclinedShearLoad(heavy, invalidResponse), "catch rejects invalid elapsed time");
        invalidResponse = *heavyRelease;
        invalidResponse.elasticQuarterPeriodSeconds = 0.0;
        check(!catchInclinedShearLoad(heavy, invalidResponse), "catch rejects a zero elastic quarter period");

        auto invalidConfiguration = heavy;
        invalidConfiguration.massKilograms = 0.0;
        check(!catchInclinedShearLoad(invalidConfiguration, *heavyRelease), "catch requires a positive loading mass");
        invalidConfiguration = heavy;
        invalidConfiguration.gravityMetersPerSecondSquared = invalid;
        check(!catchInclinedShearLoad(invalidConfiguration, *heavyRelease), "catch requires finite gravity");
    }

    // At this numerical scale the elastic equilibrium displacement overflows, while the actual
    // first excursion is finite on both sides of yield and is dominated by constant gravity.
    constexpr InclinedShearConfiguration extremeOverload{
        {1e108, 1.0, 1e-221, 1e-221}, 1e-30, 1e10, std::numbers::pi / 2.0,
    };
    const auto extremeElastic = evaluateInclinedShearRelease(extremeOverload, 1e49);
    check(extremeElastic && near(extremeElastic->heightDropMeters / 1e108, 0.5) &&
        near(extremeElastic->speedAlongSlopeMetersPerSecond / 1e59, 1.0),
        "finite elastic motion survives an unrepresentable equilibrium displacement");
    const auto extremePlastic = evaluateInclinedShearRelease(extremeOverload, 2e49);
    check(extremePlastic && near(extremePlastic->heightDropMeters / 1e108, 2.0) &&
        near(extremePlastic->speedAlongSlopeMetersPerSecond / 1e59, 2.0) &&
        near(extremePlastic->kineticEnergyJoules / extremePlastic->gravityWorkJoules, 1.0),
        "finite yield speed preserves the gravity work balance at extreme overload");

    constexpr InclinedShearConfiguration stiffLayer{{1e5, 1.0, 1e200, 1e200}, 1e-110, 0.0, 0.0};
    const auto stiffRelease = evaluateInclinedShearRelease(stiffLayer, 0.0);
    check(stiffRelease && near(stiffRelease->elasticQuarterPeriodSeconds * std::sqrt(1e305), std::numbers::pi / 2.0),
        "finite frequency survives overflow of yield force divided by mass");
    return failures;
}

} // namespace derivean::simulation::test
