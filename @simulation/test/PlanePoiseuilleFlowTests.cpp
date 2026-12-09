#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"
#include "plane-poiseuille-flow/fn/EvaluatePlanePoiseuilleFlow.hpp"
#include "plane-poiseuille-flow/fn/SamplePlanePoiseuilleVelocity.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runPlanePoiseuilleFlowTests() {
    using namespace planePoiseuilleFlow;
    int failures = 0;
    const auto check = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };
    const auto near = [](double actual, double expected) {
        return std::abs(actual - expected) < 1e-13 * std::abs(expected);
    };
    const auto headPressure = [](double headMeters) {
        return hydrostaticHead::computeHydrostaticHeadPressurePascals(1200.0, 10.0, headMeters);
    };
    const auto evaluate = [&](double headMeters) {
        const auto pressure = headPressure(headMeters);
        return pressure ? evaluatePlanePoiseuilleFlow({0.002, 0.02, 0.01, 2.0, *pressure}) : std::nullopt;
    };
    const auto strain = [](const PlanePoiseuilleResponse& flow) {
        return elasticShear::evaluateSimpleShear({0.01, 0.02 * 0.01, 2e9, flow.forceOnEachWallNewtons});
    };

    check(headPressure(0.1) == 1200.0 && headPressure(-0.1) == -1200.0 &&
        hydrostaticHead::computeHydrostaticHeadPressurePascals(1200.0, 0.0, 0.1) == 0.0 &&
        !hydrostaticHead::computeHydrostaticHeadPressurePascals(1200.0, -10.0, 0.1),
        "Hydrostatic head has the expected magnitudes and sign");

    // Independent channel: 1200 Pa over 2 cm gives 60 Pa at the walls of a 2 mm gap.
    const auto forward = evaluate(0.1);
    check(forward && near(forward->centerlineSpeedMetersPerSecond, 0.015) &&
        near(forward->volumeFlowCubicMetersPerSecond, 2e-7) && near(forward->wallShearStressPascals, 60.0) &&
        near(forward->forceOnEachWallNewtons, 0.012) && near(forward->pressureForceOnFluidNewtons, 0.024) &&
        near(2.0 * forward->forceOnEachWallNewtons, forward->pressureForceOnFluidNewtons),
        "Poiseuille flow matches the reference speed, flow and steady balance of pressure and wall forces");
    check(forward && samplePlanePoiseuilleVelocityMetersPerSecond(forward->centerlineSpeedMetersPerSecond, 0.0) == 0.0 &&
        samplePlanePoiseuilleVelocityMetersPerSecond(forward->centerlineSpeedMetersPerSecond, 1.0) == 0.0 &&
        near(samplePlanePoiseuilleVelocityMetersPerSecond(forward->centerlineSpeedMetersPerSecond, 0.25), 0.01125) &&
        near(samplePlanePoiseuilleVelocityMetersPerSecond(forward->centerlineSpeedMetersPerSecond, 0.5), 0.015),
        "The parabolic profile vanishes at both walls and peaks at the center");
    check(forward && near(forward->pressurePowerWatts, 0.00024) &&
        near(forward->viscousHeatingWatts, forward->pressurePowerWatts),
        "Pressure work agrees with the independent viscous heating integral");

    const auto reverse = evaluate(-0.1);
    const auto doubled = evaluate(0.2);
    const auto stopped = evaluate(0.0);
    const auto forwardStrain = forward ? strain(*forward) : std::nullopt;
    const auto reverseStrain = reverse ? strain(*reverse) : std::nullopt;
    const auto doubledStrain = doubled ? strain(*doubled) : std::nullopt;
    const auto stoppedStrain = stopped ? strain(*stopped) : std::nullopt;
    check(forwardStrain && reverseStrain && doubledStrain && stoppedStrain && forward && doubled && reverse && stopped &&
        near(forwardStrain->lateralDisplacementMeters, 3e-10) &&
        near(reverseStrain->lateralDisplacementMeters, -3e-10) &&
        near(doubledStrain->lateralDisplacementMeters, 6e-10) &&
        stoppedStrain->lateralDisplacementMeters == 0.0 && stopped->viscousHeatingWatts == 0.0 &&
        near(reverse->viscousHeatingWatts, forward->viscousHeatingWatts) &&
        near(doubled->viscousHeatingWatts, 4.0 * forward->viscousHeatingWatts),
        "Reservoir head drives the expected specimen displacement, reverse motion and steady dissipation");
    check(!evaluatePlanePoiseuilleFlow({0.0, 0.02, 0.01, 2.0, 1200.0}) &&
        !evaluatePlanePoiseuilleFlow({0.002, -0.02, 0.01, 2.0, 1200.0}) &&
        !evaluatePlanePoiseuilleFlow({0.002, 0.02, 0.0, 2.0, 1200.0}) &&
        !evaluatePlanePoiseuilleFlow({0.002, 0.02, 0.01, 0.0, 1200.0}) &&
        !evaluatePlanePoiseuilleFlow({0.002, 0.02, 0.01, 2.0, std::numeric_limits<double>::max()}),
        "The channel rejects invalid dimensions, viscosity and non-finite solutions");
    const auto tinyGradient = evaluatePlanePoiseuilleFlow({1.0, 1e100, 1e200, 1e200, 1e100});
    const auto stoppedWideGap = evaluatePlanePoiseuilleFlow({1e200, 1.0, 1e200, 1.0, 0.0});
    check(tinyGradient && std::abs(tinyGradient->viscousHeatingWatts / (1e100 / 12.0) - 1.0) < 1e-14 &&
        stoppedWideGap && stoppedWideGap->viscousHeatingWatts == 0.0,
        "the energy integral handles a tiny gradient and zero pressure without squaring or forming gap volume");
    return failures;
}

} // namespace derivean::simulation::test
