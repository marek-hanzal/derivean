#include "connected-liquid-columns/fn/AdvanceConnectedLiquidColumns.hpp"
#include "connected-liquid-columns/fn/MeasureConnectedLiquidColumns.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runConnectedLiquidColumnTests() {
    using namespace connectedLiquidColumns;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Connected liquid columns: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-12; };
    // Two 2 m² columns, 6 m combined height, and a 2 m passage with a 1 m² section.
    // The total liquid length divided by area is 5 m⁻¹, giving 1 rad/s for g = 5 m/s².
    constexpr ConnectedLiquidColumnGeometry geometry{2.0, 1.0, 2.0, 1.0, 3.0, 5.0};
    constexpr ConnectedLiquidColumnState unequal{8.0, 4.0, 0.0};
    constexpr double quarterPeriod = std::numbers::pi / 2.0;
    const auto start = measureConnectedLiquidColumns(geometry, unequal);
    const auto first = advanceConnectedLiquidColumns(geometry, unequal, quarterPeriod / 2.0);
    const auto middle = advanceConnectedLiquidColumns(geometry, unequal, quarterPeriod);
    if (!start || !first || !middle) {
        check(false, "the submerged reference pair evaluates over the first quarter period");
        return failures;
    }
    check(near(start->undampedPeriodSeconds, 2.0 * std::numbers::pi) && near(start->hydrostaticHeadPressurePascals, 30.0) &&
        near(first->leftVolumeCubicMeters, 6.0 + std::numbers::sqrt2) &&
        near(first->rightVolumeCubicMeters, 6.0 - std::numbers::sqrt2) &&
        near(first->leftToRightFlowCubicMetersPerSecond, std::numbers::sqrt2),
        "a positive head starts positive flow and changes both volumes by the same amount");

    const auto middleReading = measureConnectedLiquidColumns(geometry, *middle);
    check(middleReading && near(middleReading->leftSurfaceHeightMeters, 3.0) &&
        near(middleReading->rightSurfaceHeightMeters, 3.0) && near(middleReading->hydrostaticHeadPressurePascals, 0.0) &&
        near(middle->leftToRightFlowCubicMetersPerSecond, 2.0) &&
        near(start->totalMassKilograms, 42.0) && near(middleReading->totalMassKilograms, 42.0) &&
        near(start->gravitationalEnergyJoules, 315.0) && near(middleReading->gravitationalEnergyJoules, 285.0) &&
        near(middleReading->kineticEnergyJoules, 30.0),
        "equal levels reached in motion retain flow and convert gravitational energy to kinetic energy");

    const auto twoSteps = advanceConnectedLiquidColumns(geometry, *first, quarterPeriod / 2.0);
    const auto reversed = advanceConnectedLiquidColumns(geometry, unequal, quarterPeriod * 2.0);
    const auto returned = advanceConnectedLiquidColumns(geometry, unequal, quarterPeriod * 4.0);
    check(twoSteps && near(twoSteps->leftVolumeCubicMeters, middle->leftVolumeCubicMeters) &&
        near(twoSteps->rightVolumeCubicMeters, middle->rightVolumeCubicMeters) &&
        near(twoSteps->leftToRightFlowCubicMetersPerSecond, middle->leftToRightFlowCubicMetersPerSecond) &&
        reversed && near(reversed->leftVolumeCubicMeters, unequal.rightVolumeCubicMeters) &&
        near(reversed->rightVolumeCubicMeters, unequal.leftVolumeCubicMeters) && near(reversed->leftToRightFlowCubicMetersPerSecond, 0.0) &&
        returned && near(returned->leftVolumeCubicMeters, unequal.leftVolumeCubicMeters) &&
        near(returned->rightVolumeCubicMeters, unequal.rightVolumeCubicMeters) && near(returned->leftToRightFlowCubicMetersPerSecond, 0.0),
        "split time agrees with one step and the undamped solution returns after one period");

    const auto level = advanceConnectedLiquidColumns(geometry, {6.0, 6.0, 0.0}, 10000.0);
    const auto immediate = advanceConnectedLiquidColumns(geometry, unequal, 0.0);
    const auto tinyStep = advanceConnectedLiquidColumns(geometry, unequal, 1e-10);
    check(level && level->leftVolumeCubicMeters == 6.0 && level->rightVolumeCubicMeters == 6.0 &&
        level->leftToRightFlowCubicMetersPerSecond == 0.0 && immediate &&
        immediate->leftVolumeCubicMeters == unequal.leftVolumeCubicMeters &&
        tinyStep && near(tinyStep->leftToRightFlowCubicMetersPerSecond / 1e-10, 2.0),
        "a level pair at rest stays at rest and the initial acceleration follows the head difference");

    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(!advanceConnectedLiquidColumns(geometry, unequal, invalid) &&
        !advanceConnectedLiquidColumns(geometry, unequal, -0.5) &&
        !advanceConnectedLiquidColumns(geometry, {10.0, 2.0, 0.0}, 0.0) &&
        !advanceConnectedLiquidColumns(geometry, {6.0, 6.0, 5.0}, quarterPeriod) &&
        !measureConnectedLiquidColumns(geometry, {invalid, 4.0, 0.0}),
        "invalid inputs and motions that would expose the connection are rejected");
    return failures;
}

} // namespace derivean::simulation::test
