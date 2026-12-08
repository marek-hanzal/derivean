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

    // 24 times viscosity gives the passage resistance for this geometry. R = 30 makes damping critical.
    auto criticalGeometry = geometry;
    criticalGeometry.passageDynamicViscosityPascalSeconds = 1.25;
    const auto critical = advanceConnectedLiquidColumns(criticalGeometry, unequal, 1.0);
    const auto criticalReading = critical ? measureConnectedLiquidColumns(criticalGeometry, *critical) : std::nullopt;
    const double remainingExponentialSquare = std::exp(-2.0);
    // At critical damping the independent dissipation integral is 30 * integral((2 t exp(-t))²) from 0 to 1.
    const double expectedHeat = 30.0 * (1.0 - 5.0 * remainingExponentialSquare);
    check(critical && criticalReading && near(critical->leftToRightFlowCubicMetersPerSecond, 2.0 / std::numbers::e) &&
        near(criticalReading->viscousPowerWatts, 120.0 * remainingExponentialSquare) &&
        near(critical->accumulatedHeatJoules, expectedHeat) &&
        near(criticalReading->gravitationalEnergyJoules + criticalReading->kineticEnergyJoules + critical->accumulatedHeatJoules, 315.0),
        "viscous work agrees with the independent analytic integral of resistance times flow squared");

    constexpr ConnectedLiquidColumnGeometry viscousFixture{1e-4, 1e-5, 0.01, 0.001, 3000.0, 6.27, 10.0};
    constexpr ConnectedLiquidColumnState fixtureStart{1.5e-6, 0.5e-6, 0.0};
    const auto fixtureInitial = measureConnectedLiquidColumns(viscousFixture, fixtureStart);
    const auto oneMinute = advanceConnectedLiquidColumns(viscousFixture, fixtureStart, 60.0);
    const auto later = oneMinute ? advanceConnectedLiquidColumns(viscousFixture, *oneMinute, 300.0) : std::nullopt;
    const auto combined = advanceConnectedLiquidColumns(viscousFixture, fixtureStart, 360.0);
    const auto settled = later ? advanceConnectedLiquidColumns(viscousFixture, *later, 3600.0) : std::nullopt;
    const auto settledReading = settled ? measureConnectedLiquidColumns(viscousFixture, *settled) : std::nullopt;
    check(fixtureInitial && oneMinute && later && combined && settled && settledReading &&
        fixtureStart.leftVolumeCubicMeters > oneMinute->leftVolumeCubicMeters &&
        oneMinute->leftVolumeCubicMeters > later->leftVolumeCubicMeters &&
        later->leftVolumeCubicMeters > settled->leftVolumeCubicMeters &&
        settled->leftVolumeCubicMeters > settled->rightVolumeCubicMeters &&
        settled->leftToRightFlowCubicMetersPerSecond > 0.0 &&
        settled->leftToRightFlowCubicMetersPerSecond < later->leftToRightFlowCubicMetersPerSecond &&
        settled->accumulatedHeatJoules > later->accumulatedHeatJoules &&
        std::abs(later->leftVolumeCubicMeters - combined->leftVolumeCubicMeters) < 1e-20 &&
        std::abs(later->leftToRightFlowCubicMetersPerSecond - combined->leftToRightFlowCubicMetersPerSecond) < 1e-20 &&
        near(later->accumulatedHeatJoules, combined->accumulatedHeatJoules) &&
        near(settledReading->totalMassKilograms, fixtureInitial->totalMassKilograms) &&
        near(settledReading->gravitationalEnergyJoules + settledReading->kineticEnergyJoules + settled->accumulatedHeatJoules,
            fixtureInitial->gravitationalEnergyJoules),
        "strong passage resistance settles monotonically, retaining mass and energy across unequal time jumps");
    const auto viscousRest = advanceConnectedLiquidColumns(viscousFixture, {1e-6, 1e-6, 0.0, 1e-7}, 3600.0);
    check(viscousRest && viscousRest->leftVolumeCubicMeters == 1e-6 && viscousRest->rightVolumeCubicMeters == 1e-6 &&
        viscousRest->leftToRightFlowCubicMetersPerSecond == 0.0 && viscousRest->accumulatedHeatJoules == 1e-7,
        "an equal start with zero flow keeps its levels and stored heat");

    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(!advanceConnectedLiquidColumns(geometry, unequal, invalid) &&
        !advanceConnectedLiquidColumns(geometry, unequal, -0.5) &&
        !advanceConnectedLiquidColumns(geometry, {10.0, 2.0, 0.0}, 0.0) &&
        !advanceConnectedLiquidColumns(geometry, {6.0, 6.0, 5.0}, quarterPeriod) &&
        !measureConnectedLiquidColumns(geometry, {invalid, 4.0, 0.0}) &&
        !advanceConnectedLiquidColumns(criticalGeometry, {8.0, 4.0, 0.0, -1.0}, 1.0),
        "invalid inputs and motions that would expose the connection are rejected");
    return failures;
}

} // namespace derivean::simulation::test
