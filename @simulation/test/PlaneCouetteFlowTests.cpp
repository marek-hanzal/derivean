#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "plane-couette-flow/fn/EvaluatePlaneCouetteFlow.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runPlaneCouetteFlowTests() {
    using namespace planeCouetteFlow;
    int failures = 0;
    const auto check = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };

    // Independent fixture: an 8 Pa·s liquid, a 2 mm gap and 5 cm² area. At 1 cm/s, tau = 40 Pa.
    PlaneCouetteInput input{0.002, 0.0005, 8.0, 0.01};
    const auto initial = evaluatePlaneCouetteFlow(input);
    check(initial && initial->velocityGradientPerSecond == 5.0 && initial->shearStressPascals == 40.0 &&
        std::abs(initial->forceOnStationaryWallNewtons - 0.02) < 1e-16 &&
        std::abs(initial->drivingWallPowerWatts - 0.0002) < 1e-17 &&
        std::abs(initial->viscousHeatingWatts - initial->drivingWallPowerWatts) < 1e-17,
        "Couette traction and the integrated volumetric heating agree with the independent fixture");

    const auto sample = [&](const PlaneCouetteResponse& flow) {
        return elasticShear::evaluateSimpleShear({0.01, input.wallAreaSquareMeters, 2e9, flow.forceOnStationaryWallNewtons});
    };
    const auto firstSample = initial ? sample(*initial) : std::nullopt;
    check(firstSample && std::abs(firstSample->lateralDisplacementMeters - 2e-10) < 1e-23 &&
        std::abs(firstSample->elasticEnergyJoules - 2e-12) < 1e-25,
        "The Couette wall force drives the expected elastic displacement and stored energy");

    input.movingWallSpeedMetersPerSecond = 0.02;
    const auto faster = evaluatePlaneCouetteFlow(input);
    const auto fasterSample = faster ? sample(*faster) : std::nullopt;
    check(initial && faster && firstSample && fasterSample &&
        fasterSample->lateralDisplacementMeters == 2.0 * firstSample->lateralDisplacementMeters &&
        faster->drivingWallPowerWatts == 4.0 * initial->drivingWallPowerWatts &&
        faster->viscousHeatingWatts == 4.0 * initial->viscousHeatingWatts,
        "Doubling wall speed doubles displacement and quadruples power and heating");

    input.movingWallSpeedMetersPerSecond = -0.02;
    const auto reversed = evaluatePlaneCouetteFlow(input);
    const auto reversedSample = reversed ? sample(*reversed) : std::nullopt;
    check(faster && reversed && fasterSample && reversedSample &&
        reversedSample->lateralDisplacementMeters == -fasterSample->lateralDisplacementMeters &&
        reversed->drivingWallPowerWatts == faster->drivingWallPowerWatts &&
        reversed->viscousHeatingWatts == faster->viscousHeatingWatts,
        "Reversing the wall reverses displacement while dissipation stays positive");

    input.movingWallSpeedMetersPerSecond = 0.0;
    const auto stopped = evaluatePlaneCouetteFlow(input);
    const auto stoppedSample = stopped ? sample(*stopped) : std::nullopt;
    check(stopped && stoppedSample && stopped->drivingWallPowerWatts == 0.0 && stopped->viscousHeatingWatts == 0.0 &&
        stoppedSample->lateralDisplacementMeters == 0.0 && stoppedSample->elasticEnergyJoules == 0.0,
        "Stopping the wall removes both viscous heating and elastic loading");
    const auto tinyGradient = evaluatePlaneCouetteFlow({1e100, 1e200, 1e200, 1e-100});
    const auto stoppedWideGap = evaluatePlaneCouetteFlow({1e200, 1e200, 1.0, 0.0});
    check(tinyGradient && std::abs(tinyGradient->viscousHeatingWatts / 1e100 - 1.0) < 1e-14 &&
        stoppedWideGap && stoppedWideGap->viscousHeatingWatts == 0.0,
        "the energy integral handles a tiny gradient and a stopped wall without forming gap volume");
    check(!evaluatePlaneCouetteFlow({0.0, 0.0005, 8.0, 0.01}) &&
        !evaluatePlaneCouetteFlow({0.002, -0.0005, 8.0, 0.01}) &&
        !evaluatePlaneCouetteFlow({0.002, 0.0005, 0.0, 0.01}) &&
        !evaluatePlaneCouetteFlow({0.002, 0.0005, 8.0, std::numeric_limits<double>::infinity()}) &&
        !evaluatePlaneCouetteFlow({0.002, 0.0005, 8.0, std::numeric_limits<double>::max()}),
        "The Couette rule rejects invalid inputs and non-finite responses");
    return failures;
}

} // namespace derivean::simulation::test
