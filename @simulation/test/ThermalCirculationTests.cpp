#include "thermal-circulation/fn/EvaluateThermalCirculation.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runThermalCirculationTests() {
    using namespace thermalCirculation;
    constexpr ThermalCirculationLoop loop{2.0, 4.0, 0.1, 0.01, 1000.0, 1010.0, 10.0, 1.0};
    constexpr double massKilograms = 12.06;
    constexpr double inletPressurePascals = 200.0;
    constexpr double channelAreaSquareMeters = 0.001;
    constexpr double inertance = 12.06e6;
    constexpr double resistance = 1.44e9;
    constexpr double terminalVolumeFlow = inletPressurePascals / resistance;
    constexpr double relaxationSeconds = inertance / resistance;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Thermal circulation: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected, double relativeTolerance = 1e-12) {
        return std::abs(actual - expected) <= relativeTolerance * std::abs(expected);
    };

    const auto release = evaluateThermalCirculation(loop, 0.0);
    check(release && release->drivingPressurePascals == inletPressurePascals &&
        near(release->massKilograms, massKilograms) && release->upwardSpeedInLeftLegMetersPerSecond == 0.0 &&
        release->signedInterfaceTravelMeters == 0.0 && release->kineticEnergyJoules == 0.0 && release->viscousHeatJoules == 0.0,
        "nonzero head is present before acceleration");

    const auto evolved = evaluateThermalCirculation(loop, relaxationSeconds);
    const double exponential = std::exp(-1.0);
    const double expectedSpeed = terminalVolumeFlow * (1.0 - exponential) / channelAreaSquareMeters;
    const double expectedTravel = terminalVolumeFlow * relaxationSeconds * exponential / channelAreaSquareMeters;
    const double expectedHeat = inletPressurePascals * terminalVolumeFlow * relaxationSeconds *
        (2.0 * exponential - 0.5 * (1.0 + exponential * exponential));
    check(evolved && near(evolved->upwardSpeedInLeftLegMetersPerSecond, expectedSpeed) &&
        near(evolved->signedInterfaceTravelMeters, expectedTravel) && near(evolved->viscousHeatJoules, expectedHeat),
        "flow, interface translation and heat match the analytic solution at one relaxation time");

    for (double relaxationTimes : {1e-6, 0.0099, 0.0101, 1.0, 1e5}) {
        const auto readings = evaluateThermalCirculation(loop, relaxationTimes * relaxationSeconds);
        check(readings && readings->signedInterfaceTravelMeters > 0.0 && readings->viscousHeatJoules > 0.0 &&
            near(readings->massKilograms, massKilograms) &&
            near(readings->kineticEnergyJoules + readings->viscousHeatJoules, readings->releasedGravitationalEnergyJoules),
            "fixed inventories and the independently computed gravitational ledger hold from startup to steady flow");
    }

    auto reversedLoop = loop;
    reversedLoop.leftDensityKilogramsPerCubicMeter = loop.rightDensityKilogramsPerCubicMeter;
    reversedLoop.rightDensityKilogramsPerCubicMeter = loop.leftDensityKilogramsPerCubicMeter;
    const auto reversed = evaluateThermalCirculation(reversedLoop, relaxationSeconds);
    check(evolved && reversed && reversed->upwardSpeedInLeftLegMetersPerSecond == -evolved->upwardSpeedInLeftLegMetersPerSecond &&
        reversed->signedInterfaceTravelMeters == -evolved->signedInterfaceTravelMeters &&
        reversed->viscousHeatJoules == evolved->viscousHeatJoules && reversed->massKilograms == evolved->massKilograms,
        "switching the columns reverses flow and conserves mass and heat production");
    auto neutralLoop = loop;
    neutralLoop.rightDensityKilogramsPerCubicMeter = neutralLoop.leftDensityKilogramsPerCubicMeter;
    const auto neutral = evaluateThermalCirculation(neutralLoop, 100000.0);
    check(neutral && neutral->drivingPressurePascals == 0.0 && neutral->upwardSpeedInLeftLegMetersPerSecond == 0.0 &&
        neutral->signedInterfaceTravelMeters == 0.0 && neutral->viscousHeatJoules == 0.0,
        "equal-density legs stay at rest");
    check(!evaluateThermalCirculation(loop, 100000.0) && !evaluateThermalCirculation(reversedLoop, 100000.0) &&
        !evaluateThermalCirculation(loop, -1.0), "the startup solution stops at the end of the horizontal return");
    return failures;
}

} // namespace derivean::simulation::test
