#include "thermal-circulation/fn/EvaluateThermalCirculation.hpp"
#include "hydraulic-startup/fn/FindHydraulicStartupTime.hpp"
#include "thermal-circulation-advection/fn/MeasureThermalCirculationLeg.hpp"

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
    check(!evaluateThermalCirculation(loop, -1.0), "negative ages are invalid");

    constexpr double cornerTravelMeters = 2.0;
    const auto cornerTime = hydraulicStartup::findHydraulicStartupTimeSeconds(
        inletPressurePascals, inertance, resistance, cornerTravelMeters * channelAreaSquareMeters);
    const double independentlyEstimatedCorner = cornerTravelMeters * channelAreaSquareMeters / terminalVolumeFlow + relaxationSeconds;
    check(cornerTime && near(*cornerTime, independentlyEstimatedCorner),
        "the first interface arrives at the corner after the integrated startup flow has moved the return's half-volume");
    const double cornerAge = cornerTime.value_or(independentlyEstimatedCorner);
    const auto beforeCorner = evaluateThermalCirculation(loop, cornerAge - 0.001);
    const auto afterCorner = evaluateThermalCirculation(loop, cornerAge + 0.001);
    check(beforeCorner && afterCorner && beforeCorner->incomingPlugLegVolumeFraction == 0.0 &&
        afterCorner->incomingPlugLegVolumeFraction > 0.0 &&
        near(afterCorner->drivingPressurePascals, beforeCorner->drivingPressurePascals, 2e-7) &&
        near(afterCorner->upwardSpeedInLeftLegMetersPerSecond, beforeCorner->upwardSpeedInLeftLegMetersPerSecond, 1e-7) &&
        near(afterCorner->releasedGravitationalEnergyJoules, beforeCorner->releasedGravitationalEnergyJoules, 2e-7),
        "head, flow and energy are continuous as both interfaces pass the corner");

    constexpr double slowTimeSeconds = (0.5 * loop.legHeightMeters * channelAreaSquareMeters) / terminalVolumeFlow;
    const auto advected = evaluateThermalCirculation(loop, cornerAge + slowTimeSeconds);
    const auto mirrored = evaluateThermalCirculation(reversedLoop, cornerAge + slowTimeSeconds);
    if (advected && mirrored) {
        const double fraction = advected->incomingPlugLegVolumeFraction;
        const auto left = measureThermalCirculationLeg(3000.0, 2000.0, 1000.0, 1010.0, fraction);
        const auto right = measureThermalCirculationLeg(2000.0, 3000.0, 1010.0, 1000.0, fraction);
        const double enthalpyPerVolumeOverSpecificHeat = left && right
            ? left->meanDensityKilogramsPerCubicMeter * left->meanTemperatureKelvin +
                right->meanDensityKilogramsPerCubicMeter * right->meanTemperatureKelvin
            : 0.0;
        check(near(fraction, 0.5 * (1.0 - exponential), 3e-6) &&
            near(advected->drivingPressurePascals, inletPressurePascals * exponential, 3e-6) &&
            near(advected->upwardSpeedInLeftLegMetersPerSecond, terminalVolumeFlow * exponential / channelAreaSquareMeters, 3e-6),
            "an independent high-friction limit predicts the transported volume and the feedback on head and speed");
        check(left && right && near(enthalpyPerVolumeOverSpecificHeat, 1000.0 * 3000.0 + 1010.0 * 2000.0) &&
            left->meanTemperatureKelvin < 3000.0 && right->meanTemperatureKelvin > 2000.0 && near(advected->massKilograms, massKilograms) &&
            near(advected->kineticEnergyJoules + advected->viscousHeatJoules, advected->releasedGravitationalEnergyJoules),
            "equal volume exchange transports sensible enthalpy, and viscous work and kinetic energy balance potential loss");
        check(mirrored->signedInterfaceTravelMeters == -advected->signedInterfaceTravelMeters &&
            mirrored->drivingPressurePascals == -advected->drivingPressurePascals &&
            mirrored->incomingPlugLegVolumeFraction == fraction && mirrored->viscousHeatJoules == advected->viscousHeatJoules,
            "mirroring the initial temperatures reverses transport while keeping the energy budget");
    } else {
        check(false, "both circulation directions reach the leg-transport checkpoint");
    }

    const auto settled = evaluateThermalCirculation(loop, cornerAge + 40.0 * slowTimeSeconds);
    check(settled && near(settled->incomingPlugLegVolumeFraction, 0.5) &&
        settled->upwardSpeedInLeftLegMetersPerSecond < 1e-15 && std::abs(settled->drivingPressurePascals) < 1e-12 &&
        near(settled->viscousHeatJoules, inletPressurePascals * channelAreaSquareMeters * (cornerTravelMeters + 0.25 * loop.legHeightMeters)),
        "the isolated loop approaches equal heads and retains the dissipated gravitational energy");
    check(!measureThermalCirculationLeg(3000.0, 2000.0, 0.0, 1000.0, 0.0) &&
        !measureThermalCirculationLeg(3000.0, 2000.0, 1000.0, 1000.0, 1.01),
        "leg averages reject invalid density and volume fractions");
    return failures;
}

} // namespace derivean::simulation::test
