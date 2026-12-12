#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/schema/SimulationClock.hpp"

#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::test {

int runSimulationClockTickAndToleranceTests() {
    int failureCount = 0;

    // Issue #132: Split SimulationClock live 1x ticking (60 canonical 1/60 s ticks) and smooth solar azimuth
    // + arc progression at t = 0, 1 My, 9 My (>= 2^48 s), and 4.5 Gyr, plus clock-derived tolerances.
    const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    const std::array<double, 4> probeEpochSeconds{
        0.0,
        1.0e6 * testCanonicalJulianYearSeconds,
        9.0e6 * testCanonicalJulianYearSeconds,
        orbitConfiguration.tidalCalibrationHorizonSeconds,
    };

    // Equal power-of-two subdivisions add to exactly the original
    // duration, including when a subtotal needs more than 53 bits.
    const double day = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, {}).solarDaySeconds;
    const auto sameEndpoint = [](time::SimulationClock start, double seconds, unsigned count) {
        auto partitioned = start;
        for (unsigned pulse = 0; pulse < count; ++pulse) {
            partitioned = chronology::planPlanetAdvance(partitioned, seconds / count).value();
        }
        return time::areSimulationClocksEqual(partitioned, chronology::planPlanetAdvance(start, seconds).value());
    };
    requireSimulationCondition(failureCount,
                               sameEndpoint({}, day, 8) && sameEndpoint({testFullDaySeconds}, 19999.9, 8) &&
                                   sameEndpoint({}, 239999.9, 8) && sameEndpoint({}, 239999.9, 16) &&
                                   sameEndpoint({0, 1.0e-6}, 2147483648.000002, 16),
                               "Fractional pulses preserve exact endpoints before, across and after daily rollover");

    bool allEpochsTickAndAzimuthValid = true;
    for (const double epochSeconds : probeEpochSeconds) {
        const time::SimulationClock startClock = time::makeSimulationClock(epochSeconds, 0.0);
        time::SimulationClock currentClock = startClock;
        const auto startAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, startClock);
        auto previousAstronomy = startAstronomy;
        double accumulatedSubsolarAzimuthSweepRadians = 0.0;

        for (int tickIndex = 0; tickIndex < 60; ++tickIndex) {
            const time::SimulationClock tickStartClock = currentClock;
            const time::SimulationClock tickEndClock =
                time::advanceSimulationClock(tickStartClock, testCanonicalMicroStepSeconds);
            const double tickDurationSeconds =
                time::computeSimulationClockDifferenceSeconds(tickEndClock, tickStartClock);
            if (time::compareSimulationClocks(tickEndClock, tickStartClock) <= 0 ||
                std::abs(tickDurationSeconds - testCanonicalMicroStepSeconds) > 1.0e-13) {
                allEpochsTickAndAzimuthValid = false;
            }

            const time::SimulationClock reconstructedStartClock = time::clampNonNegativeSimulationClock(
                time::advanceSimulationClock(tickEndClock, -testCanonicalMicroStepSeconds));
            if (std::abs(time::computeSimulationClockDifferenceSeconds(reconstructedStartClock, tickStartClock)) >
                1.0e-13) {
                allEpochsTickAndAzimuthValid = false;
            }

            const auto tickAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, tickEndClock);
            const double previousAzimuthRadians = std::atan2(previousAstronomy.sunDirectionUnit.coordinateZ,
                                                             previousAstronomy.sunDirectionUnit.coordinateX);
            const double currentAzimuthRadians =
                std::atan2(tickAstronomy.sunDirectionUnit.coordinateZ, tickAstronomy.sunDirectionUnit.coordinateX);
            const double stepAzimuthDeltaRadians =
                wrapSignedAngleRadians(currentAzimuthRadians - previousAzimuthRadians);
            if (stepAzimuthDeltaRadians <= 0.0) {
                allEpochsTickAndAzimuthValid = false;
            }
            accumulatedSubsolarAzimuthSweepRadians += stepAzimuthDeltaRadians;
            previousAstronomy = tickAstronomy;
            currentClock = tickEndClock;
        }

        const double totalElapsedOneSecond = time::computeSimulationClockDifferenceSeconds(currentClock, startClock);
        const double expectedOneSecondSweepRadians = wrapSignedAngleRadians(
            previousAstronomy.wrappedSubsolarWestAngleRadians - startAstronomy.wrappedSubsolarWestAngleRadians);
        const double azimuthRelativeError =
            std::abs(accumulatedSubsolarAzimuthSweepRadians - expectedOneSecondSweepRadians) /
            expectedOneSecondSweepRadians;
        if (std::abs(totalElapsedOneSecond - 1.0) > 1.0e-12 || azimuthRelativeError > 1.0e-5) {
            allEpochsTickAndAzimuthValid = false;
        }
    }

    const time::SimulationClock splitClockA = time::makeSimulationClock(86400.0, 2.0);
    const time::SimulationClock splitClockB = time::makeSimulationClock(86402.0, 0.0);
    const time::SimulationClock rolloverStartClock =
        time::makeSimulationClock(9.0e6 * testCanonicalJulianYearSeconds,
                                  time::kLocalClockRolloverThresholdSeconds - testCanonicalMicroStepSeconds);
    const time::SimulationClock rolloverEndClock =
        time::advanceSimulationClock(rolloverStartClock, testCanonicalMicroStepSeconds);
    const time::SimulationClock rolloverStepBackClock =
        time::advanceSimulationClock(rolloverEndClock, -testCanonicalMicroStepSeconds);
    const double rolloverDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds(rolloverEndClock, rolloverStartClock);
    const double rolloverBackDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds(rolloverStepBackClock, rolloverStartClock);
    const auto rolloverBeforeAstronomy =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolloverStepBackClock);
    const auto rolloverAfterAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolloverEndClock);
    const double rolloverAzimuthStepRadians =
        wrapSignedAngleRadians(rolloverAfterAstronomy.wrappedSubsolarWestAngleRadians -
                               rolloverBeforeAstronomy.wrappedSubsolarWestAngleRadians);
    const double expectedRolloverAzimuthRadians =
        (testTwoPiRadians / rolloverBeforeAstronomy.solarDaySeconds) * testCanonicalMicroStepSeconds;

    const bool splitAndToleranceChecksValid =
        time::areSimulationClocksEqual(splitClockA, splitClockB) &&
        std::abs(time::computeSimulationClockDifferenceSeconds(splitClockA, splitClockB)) == 0.0 &&
        std::abs(rolloverDifferenceSeconds - testCanonicalMicroStepSeconds) < 1.0e-10 &&
        std::abs(rolloverBackDifferenceSeconds) < 1.0e-10 && rolloverAzimuthStepRadians > 0.0 &&
        std::abs(rolloverAzimuthStepRadians - expectedRolloverAzimuthRadians) < 1.0e-8;

    requireSimulationCondition(
        failureCount, allEpochsTickAndAzimuthValid && splitAndToleranceChecksValid,
        "#132: Split SimulationClock advances exact 1.0000 s over 60x(1/60s) with monotonic solar azimuth across "
        "0, 1 My, 9 My, and modern age");

    // Verify 4.568 Gyr sub-ULP authority: scalar projection collapses [-1 s, 0 s, +0.25 s, -0.5 s] to one 32 s ULP,
    // while split SimulationClock operations preserve exact ordering, generation-end boundary, and clamping.
    const time::SimulationClock generationEnd = chronology::planetGenerationEnd;
    const time::SimulationClock oneSecondBeforeEnd = time::advanceSimulationClock(generationEnd, -1.0);
    const time::SimulationClock halfSecondBeforeEnd = time::advanceSimulationClock(generationEnd, -0.5);
    const time::SimulationClock quarterSecondAfterEnd = time::advanceSimulationClock(generationEnd, 0.25);
    const auto exactAdvanceToEnd = chronology::planPlanetAdvance(oneSecondBeforeEnd, 1.0);
    const auto clampedAdvanceToEnd = chronology::planPlanetAdvance(oneSecondBeforeEnd, 5.0);
    const auto quarterLiveAdvance = chronology::planPlanetAdvance(generationEnd, 0.25);
    const bool scalarProjectionCollapsesAroundBoundary =
        time::toApproximateTotalSeconds(oneSecondBeforeEnd) == generationEnd.epochSeconds &&
        time::toApproximateTotalSeconds(halfSecondBeforeEnd) == generationEnd.epochSeconds &&
        time::toApproximateTotalSeconds(quarterSecondAfterEnd) == generationEnd.epochSeconds;
    const bool splitAuthorityPreservedAroundBoundary =
        time::isFiniteSimulationClock(oneSecondBeforeEnd) &&
        !time::isFiniteSimulationClock({std::numeric_limits<double>::quiet_NaN(), 0.0}) &&
        !time::isFiniteSimulationClock({generationEnd.epochSeconds, std::numeric_limits<double>::infinity()}) &&
        !time::areSimulationClocksEqual(oneSecondBeforeEnd, generationEnd) &&
        !time::areSimulationClocksEqual(generationEnd, quarterSecondAfterEnd) &&
        time::compareSimulationClocks(oneSecondBeforeEnd, halfSecondBeforeEnd) < 0 &&
        time::compareSimulationClocks(halfSecondBeforeEnd, generationEnd) < 0 &&
        time::compareSimulationClocks(generationEnd, quarterSecondAfterEnd) < 0 &&
        std::abs(time::computeSimulationClockDifferenceSeconds(generationEnd, oneSecondBeforeEnd) - 1.0) == 0.0 &&
        std::abs(time::computeSimulationClockDifferenceSeconds(halfSecondBeforeEnd, quarterSecondAfterEnd) + 0.75) ==
            0.0 &&
        !chronology::isPlanetGenerationComplete(oneSecondBeforeEnd) &&
        !chronology::isPlanetGenerationComplete(halfSecondBeforeEnd) &&
        chronology::isPlanetGenerationComplete(generationEnd) &&
        chronology::isPlanetGenerationComplete(quarterSecondAfterEnd) &&
        chronology::computePlanetGenerationProgressFraction(oneSecondBeforeEnd) < 1.0 &&
        chronology::computePlanetGenerationProgressFraction(generationEnd) == 1.0 && exactAdvanceToEnd &&
        time::areSimulationClocksEqual(*exactAdvanceToEnd, generationEnd) && clampedAdvanceToEnd &&
        time::areSimulationClocksEqual(*clampedAdvanceToEnd, generationEnd) && quarterLiveAdvance &&
        time::areSimulationClocksEqual(*quarterLiveAdvance, quarterSecondAfterEnd);
    const double doubleMaximum = std::numeric_limits<double>::max();
    const double quietNan = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinity = std::numeric_limits<double>::infinity();
    const double representableStep = std::ldexp(1.0, 971);
    const time::SimulationClock crossEpochStart{generationEnd.epochSeconds, 16.0};
    const time::SimulationClock crossEpochEnd{generationEnd.epochSeconds + 32.0, -std::nextafter(16.0, 0.0)};
    const double crossEpochDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds(crossEpochEnd, crossEpochStart);
    const double midpointEpochDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds({generationEnd.epochSeconds, -16.0}, {1.0, 0.0});
    const time::SimulationClock extremeCancelAdvance =
        time::advanceSimulationClock({doubleMaximum, -representableStep}, representableStep);
    const bool nonFiniteAndCrossEpochGuardsValid =
        !time::isFiniteSimulationClock({1.0e308, 1.0e308}) &&
        !time::isFiniteSimulationClock({-doubleMaximum / 9.0, doubleMaximum}) &&
        !time::isFiniteSimulationClock({quietNan, 0.0}) && !time::isFiniteSimulationClock({100.0, quietNan}) &&
        !time::isFiniteSimulationClock({positiveInfinity, 0.0}) &&
        !time::areSimulationClocksEqual({quietNan, 0.0}, {0.0, 0.0}) &&
        !time::areSimulationClocksEqual({100.0, quietNan}, {100.0, 5.0}) &&
        !time::areSimulationClocksEqual({positiveInfinity, 0.0}, {0.0, 0.0}) &&
        !time::areSimulationClocksEqual({1.0e308, 1.0e308}, {1.5e308, 1.0e308}) &&
        std::isnan(time::computeSimulationClockDifferenceSeconds({quietNan, 0.0}, {0.0, 0.0})) &&
        std::isnan(time::computeSimulationClockDifferenceSeconds({positiveInfinity, 5.0}, {positiveInfinity, 2.0})) &&
        std::isinf(time::computeSimulationClockDifferenceSeconds({1.0e308, 0.0}, {-1.0e308, 0.0})) &&
        time::compareSimulationClocks(crossEpochStart, crossEpochEnd) < 0 && crossEpochDifferenceSeconds > 0.0 &&
        midpointEpochDifferenceSeconds == generationEnd.epochSeconds - 32.0 &&
        time::areSimulationClocksEqual(extremeCancelAdvance, {doubleMaximum, 0.0}) &&
        !chronology::planPlanetAdvance({positiveInfinity, 0.0}, 10.0) &&
        !chronology::planPlanetAdvance({quietNan, 0.0}, generationEnd.epochSeconds);
    requireSimulationCondition(
        failureCount,
        scalarProjectionCollapsesAroundBoundary && splitAuthorityPreservedAroundBoundary &&
            nonFiniteAndCrossEpochGuardsValid,
        "Split SimulationClock preserves exact sub-32s ordering, cross-epoch cancellation, non-finite rejection, and "
        "clamping at 4.568 Gyr");

    return failureCount;
}

} // namespace derivean::simulation::test
