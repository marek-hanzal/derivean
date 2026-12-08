#include "CoupledSettlingTests.hpp"

#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateCoupledSettling.hpp"

#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::simulation::test {

int runCoupledSettlingTests() {
    using namespace settlingEnthalpy;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Coupled settling: %s\n", message);
        }
    };
    const auto relativeError = [](double actual, double expected) { return std::abs(actual / expected - 1.0); };
    constexpr auto configuration = referenceCoupledSettling;
    const auto initial = evaluateCoupledSettling(configuration, 0.0);
    const auto day = evaluateCoupledSettling(configuration, 86400.0);
    const auto settled = evaluateCoupledSettling(configuration, 100.0 * 86400.0);
    if (!initial || !day || !settled) {
        expect(false, "reference two-layer experiment converges");
        return failures;
    }
    const auto& material = configuration.sphere.material;
    for (const auto* state : {&*day, &*settled}) {
        const double transferredMetal = state->inwardDispersedMassKilograms;
        const double counterflowMass = transferredMetal * material.carrierDensityKilogramsPerCubicMeter /
            material.dispersedDensityKilogramsPerCubicMeter;
        const double heat = state->inner.depositedHeatJoules + state->outer.depositedHeatJoules;
        const double gravityLoss = state->initialGravitationalEnergyJoules - state->gravitationalEnergyJoules;
        const double thermalGain = state->inner.thermalEnthalpyJoules + state->outer.thermalEnthalpyJoules - state->initialThermalEnthalpyJoules;
        expect(transferredMetal > 0.0 && relativeError(state->inner.dispersedMassKilograms - initial->inner.dispersedMassKilograms,
            transferredMetal) < 1.0e-12 && relativeError(initial->outer.dispersedMassKilograms - state->outer.dispersedMassKilograms,
            transferredMetal) < 1.0e-12 && relativeError(initial->inner.carrierMassKilograms - state->inner.carrierMassKilograms,
            counterflowMass) < 1.0e-12 && relativeError(state->outer.carrierMassKilograms - initial->outer.carrierMassKilograms,
            counterflowMass) < 1.0e-12, "each material is conserved across equal and opposite volume exchange");
        expect(state->inner.depositedHeatJoules > 0.0 && state->outer.depositedHeatJoules > 0.0 &&
            relativeError(heat, thermalGain) < 1.0e-9 && relativeError(heat, gravityLoss) < 1.0e-9,
            "independently integrated gravitational work heats the two layers and closes the binding-energy ledger");
        expect(relativeError(state->inner.thermalEnthalpyJoules - initial->inner.thermalEnthalpyJoules,
            state->inwardAdvectedEnthalpyJoules + state->inner.depositedHeatJoules) < 1.0e-10 &&
            relativeError(state->outer.thermalEnthalpyJoules - initial->outer.thermalEnthalpyJoules,
            -state->inwardAdvectedEnthalpyJoules + state->outer.depositedHeatJoules) < 1.0e-10,
            "each layer receives its own gravitational heat and its signed advected enthalpy");
        expect(state->inner.temperatureKelvin > initial->inner.temperatureKelvin &&
            state->outer.temperatureKelvin > initial->outer.temperatureKelvin &&
            state->inner.dispersedMeltFraction == 1.0 && state->outer.carrierMeltFraction == 1.0,
            "dissipation raises the temperature of both fully liquid layers");
    }

    auto warmOuter = configuration;
    auto warmInner = configuration;
    warmOuter.initialOuterTemperatureKelvin += 100.0;
    warmInner.initialInnerTemperatureKelvin += 100.0;
    // These short runs use one conservative exchange so the donor temperatures are known exactly.
    const auto hotMetal = evaluateCoupledSettling(warmOuter, 60.0);
    const auto hotCarrier = evaluateCoupledSettling(warmInner, 60.0);
    if (hotMetal && hotCarrier) {
        const double sweptVolume = hotMetal->inwardDispersedMassKilograms / material.dispersedDensityKilogramsPerCubicMeter;
        const double expectedDifference = sweptVolume * 100.0 *
            (material.dispersedDensityKilogramsPerCubicMeter * configuration.dispersedEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin +
                material.carrierDensityKilogramsPerCubicMeter * configuration.carrierEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin);
        expect(hotMetal->inwardDispersedMassKilograms == hotCarrier->inwardDispersedMassKilograms &&
            relativeError(hotMetal->inwardAdvectedEnthalpyJoules - hotCarrier->inwardAdvectedEnthalpyJoules,
                expectedDifference) < 1.0e-10, "both counterflows carry enthalpy from their actual donor temperature");
    } else {
        expect(false, "warm donor fixtures converge");
    }

    auto neutral = configuration;
    neutral.sphere.material.dispersedDensityKilogramsPerCubicMeter = neutral.sphere.material.carrierDensityKilogramsPerCubicMeter;
    const auto neutralResult = evaluateCoupledSettling(neutral, 86400.0);
    expect(neutralResult && neutralResult->inwardDispersedMassKilograms == 0.0 && neutralResult->inwardAdvectedEnthalpyJoules == 0.0 &&
        neutralResult->inner.depositedHeatJoules == 0.0 && neutralResult->outer.depositedHeatJoules == 0.0,
        "equal density produces neither displacement nor heating");
    auto reverse = configuration;
    std::swap(reverse.sphere.material.dispersedDensityKilogramsPerCubicMeter, reverse.sphere.material.carrierDensityKilogramsPerCubicMeter);
    const auto reverseResult = evaluateCoupledSettling(reverse, 86400.0);
    expect(reverseResult && reverseResult->inwardDispersedMassKilograms < 0.0 && reverseResult->inner.depositedHeatJoules > 0.0 &&
        reverseResult->outer.depositedHeatJoules > 0.0, "reverse density contrast reverses the transport while still dissipating heat");
    return failures;
}

} // namespace derivean::simulation::test
