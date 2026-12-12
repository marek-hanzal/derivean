#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runSimulationClockRolloverContinuityTests() {
    int failureCount = 0;

    // Issue #132 v2 Finding 1: Exact 1-day clock rollover at 4.5 Gyr after ~5,184,000 live 1/60 s ticks,
    // arbitrary (epochSeconds, localSeconds) decomposition invariance, and solar-arc end-to-start continuity.
    const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    const double horizonEpochSeconds = orbitConfiguration.tidalCalibrationHorizonSeconds;
    time::SimulationClock liveClock = time::makeSimulationClock(horizonEpochSeconds, 0.0);
    time::SimulationClock preRolloverClock = liveClock;
    time::SimulationClock postRolloverClock = liveClock;
    // Rounding can renormalize an epoch earlier. Locate the day by
    // physical elapsed time and check the exact live rollover separately.
    const time::SimulationClock nextDay{horizonEpochSeconds, testFullDaySeconds};
    const auto finalLivePulse =
        time::advanceSimulationClock({horizonEpochSeconds, testFullDaySeconds - 1.0 / 128}, 1.0 / 128);
    int rolloverTickIndex = -1;
    for (int tickIndex = 1; tickIndex <= 5184005; ++tickIndex) {
        const time::SimulationClock nextClock = time::advanceSimulationClock(liveClock, testCanonicalMicroStepSeconds);
        if (time::compareSimulationClocks(nextClock, nextDay) >= 0) {
            preRolloverClock = liveClock;
            postRolloverClock = nextClock;
            rolloverTickIndex = tickIndex;
            break;
        }
        liveClock = nextClock;
    }

    const time::SimulationClock unrolledPostRolloverClock = time::makeSimulationClock(
        preRolloverClock.epochSeconds, preRolloverClock.localSeconds + testCanonicalMicroStepSeconds);
    const auto preRolloverState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, preRolloverClock);
    const auto postRolloverRolledState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, postRolloverClock);
    const auto postRolloverUnrolledState =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, unrolledPostRolloverClock);
    const double rolledVersusUnrolledPhaseDifferenceRadians =
        computeMaximumAstronomyPhaseDifferenceRadians(postRolloverRolledState, postRolloverUnrolledState);

    const double rolloverSubsolarIncrementRadians = wrapSignedAngleRadians(
        postRolloverRolledState.wrappedSubsolarWestAngleRadians - preRolloverState.wrappedSubsolarWestAngleRadians);
    const double unrolledSubsolarIncrementRadians = wrapSignedAngleRadians(
        postRolloverUnrolledState.wrappedSubsolarWestAngleRadians - preRolloverState.wrappedSubsolarWestAngleRadians);
    const double rolloverTickJumpErrorRadians =
        std::abs(rolloverSubsolarIncrementRadians - unrolledSubsolarIncrementRadians);

    double maximumDecompositionPhaseDifferenceRadians = 0.0;
    const std::array<double, 2> decompositionEpochsSeconds{
        9.0e6 * testCanonicalJulianYearSeconds,
        horizonEpochSeconds,
    };
    for (const double baseEpochSeconds : decompositionEpochsSeconds) {
        constexpr double sampleLocalOffsetSeconds = 12345.6875;
        const time::SimulationClock splitOriginal =
            time::makeSimulationClock(baseEpochSeconds, sampleLocalOffsetSeconds);
        const time::SimulationClock splitNormalized = time::normalizeSimulationClock(splitOriginal);
        const time::SimulationClock splitPlusOneDay = time::makeSimulationClock(
            baseEpochSeconds + testFullDaySeconds, sampleLocalOffsetSeconds - testFullDaySeconds);
        const time::SimulationClock splitPlusOneMillion =
            time::makeSimulationClock(baseEpochSeconds + 1.0e6, sampleLocalOffsetSeconds - 1.0e6);

        const auto referenceState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, splitOriginal);
        for (const time::SimulationClock& alternateClock : {splitNormalized, splitPlusOneDay, splitPlusOneMillion}) {
            if (!time::areSimulationClocksEqual(splitOriginal, alternateClock)) {
                maximumDecompositionPhaseDifferenceRadians = 1.0;
            }
            const auto alternateState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, alternateClock);
            maximumDecompositionPhaseDifferenceRadians =
                std::max(maximumDecompositionPhaseDifferenceRadians,
                         computeMaximumAstronomyPhaseDifferenceRadians(referenceState, alternateState));
        }

        astronomy::PlanetaryOrbitConfiguration constantSpinConfiguration = orbitConfiguration;
        constantSpinConfiguration.enableTidalSpinEvolution = false;
        const auto constantOriginalState =
            astronomy::evaluatePlanetaryAstronomy(constantSpinConfiguration, splitOriginal);
        const auto constantShiftedState =
            astronomy::evaluatePlanetaryAstronomy(constantSpinConfiguration, splitPlusOneDay);
        maximumDecompositionPhaseDifferenceRadians =
            std::max(maximumDecompositionPhaseDifferenceRadians,
                     computeMaximumAstronomyPhaseDifferenceRadians(constantOriginalState, constantShiftedState));
    }

    requireSimulationCondition(
        failureCount,
        time::areSimulationClocksEqual(finalLivePulse, nextDay) && finalLivePulse.localSeconds == 0.0 &&
            rolloverTickIndex >= 5183999 && rolloverTickIndex <= 5184002 &&
            std::abs(postRolloverClock.localSeconds) < 1.0 && rolledVersusUnrolledPhaseDifferenceRadians < 1.0e-12 &&
            std::abs(rolloverSubsolarIncrementRadians - 1.212308e-6) < 1.0e-9 &&
            rolloverTickJumpErrorRadians < 1.0e-12 && maximumDecompositionPhaseDifferenceRadians < 1.0e-12,
        "#132 v2: 1-day clock rollover (5,184,000 ticks) and arbitrary clock splits are jump-free (< 1e-12 rad)");

    return failureCount;
}

} // namespace derivean::simulation::test
