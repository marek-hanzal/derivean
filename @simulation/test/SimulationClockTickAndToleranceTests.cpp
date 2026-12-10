#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/type/SimulationClock.hpp"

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

    bool allEpochsTickAndAzimuthValid = true;
    for (const double epochSeconds : probeEpochSeconds) {
        const time::SimulationClock startClock = time::makeSimulationClock(epochSeconds, 0.0);
        time::SimulationClock currentClock = startClock;
        auto previousAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, startClock);
        double previousArcStartSubsolarWestRadians = 0.0;
        bool hasPreviousArcStart = false;
        double accumulatedSubsolarAzimuthSweepRadians = 0.0;
        double accumulatedArcHourAngleSweepRadians = 0.0;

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

            const auto tickArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, tickStartClock,
                                                                              testCanonicalMicroStepSeconds);
            if (tickArc.totalDeltaHourAngleRadians <= 0.0) {
                allEpochsTickAndAzimuthValid = false;
            }
            if (hasPreviousArcStart) {
                const double arcStartAdvanceRadians =
                    wrapSignedAngleRadians(tickArc.startSubsolarWestRadians - previousArcStartSubsolarWestRadians);
                if (arcStartAdvanceRadians <= 0.0 ||
                    std::abs(arcStartAdvanceRadians - tickArc.totalDeltaHourAngleRadians) /
                            tickArc.totalDeltaHourAngleRadians >
                        1.0e-5) {
                    allEpochsTickAndAzimuthValid = false;
                }
            }
            previousArcStartSubsolarWestRadians = tickArc.startSubsolarWestRadians;
            hasPreviousArcStart = true;
            accumulatedArcHourAngleSweepRadians += tickArc.totalDeltaHourAngleRadians;
            previousAstronomy = tickAstronomy;
            currentClock = tickEndClock;
        }

        const double totalElapsedOneSecond = time::computeSimulationClockDifferenceSeconds(currentClock, startClock);
        const auto wholeSecondArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, startClock, 1.0);
        const double azimuthRelativeError =
            std::abs(accumulatedSubsolarAzimuthSweepRadians - wholeSecondArc.totalDeltaHourAngleRadians) /
            wholeSecondArc.totalDeltaHourAngleRadians;
        const double arcAdditivityRelativeError =
            std::abs(accumulatedArcHourAngleSweepRadians - wholeSecondArc.totalDeltaHourAngleRadians) /
            wholeSecondArc.totalDeltaHourAngleRadians;
        if (std::abs(totalElapsedOneSecond - 1.0) > 1.0e-12 || azimuthRelativeError > 1.0e-5 ||
            arcAdditivityRelativeError > 1.0e-9) {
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
    const auto rolloverReferenceArc = astronomy::computeSolarIntervalArcParameters(
        orbitConfiguration, rolloverStepBackClock, testCanonicalMicroStepSeconds);
    const double rolloverAzimuthStepRadians =
        wrapSignedAngleRadians(rolloverAfterAstronomy.wrappedSubsolarWestAngleRadians -
                               rolloverBeforeAstronomy.wrappedSubsolarWestAngleRadians);
    const double rolloverAzimuthErrorRadians =
        std::abs(rolloverAzimuthStepRadians - rolloverReferenceArc.totalDeltaHourAngleRadians);

    const time::SimulationClock oneTickBeforeCenturyClock =
        time::makeSimulationClock(testCanonicalCenturySeconds, -testCanonicalMicroStepSeconds);
    const time::SimulationClock subNanosecondBeforeCenturyClock =
        time::makeSimulationClock(testCanonicalCenturySeconds, -1.0e-12);
    const time::SimulationClock oneTickBeforeDeepEpochClock =
        time::makeSimulationClock(testDeepGeologicalEpochStartSeconds, -testCanonicalMicroStepSeconds);
    const time::SimulationClock subNanosecondBeforeDeepEpochClock =
        time::makeSimulationClock(testDeepGeologicalEpochStartSeconds, -1.0e-12);
    const double centuryToleranceSeconds =
        astronomy::computeEpochTransitionToleranceSeconds(oneTickBeforeCenturyClock, testCanonicalCenturySeconds);
    const double deepEpochToleranceSeconds = astronomy::computeEpochTransitionToleranceSeconds(
        oneTickBeforeDeepEpochClock, testDeepGeologicalEpochStartSeconds);
    const double clampedBeforeCenturyQuantum =
        astronomy::computeCanonicalGeologicalEpochQuantumSeconds(oneTickBeforeCenturyClock);
    const double snappedAtCenturyQuantum =
        astronomy::computeCanonicalGeologicalEpochQuantumSeconds(subNanosecondBeforeCenturyClock);
    const double clampedBeforeDeepEpochQuantum =
        astronomy::computeCanonicalGeologicalEpochQuantumSeconds(oneTickBeforeDeepEpochClock);
    const double snappedAtDeepEpochQuantum =
        astronomy::computeCanonicalGeologicalEpochQuantumSeconds(subNanosecondBeforeDeepEpochClock);
    const double millenniumAlignmentToleranceSeconds = astronomy::computeStepAlignmentToleranceSeconds(
        time::makeSimulationClock(9.0e6 * testCanonicalJulianYearSeconds, 1.0), testCanonicalMillenniumSeconds);

    const bool splitAndToleranceChecksValid =
        time::areSimulationClocksEqual(splitClockA, splitClockB) &&
        std::abs(time::computeSimulationClockDifferenceSeconds(splitClockA, splitClockB)) == 0.0 &&
        std::abs(rolloverDifferenceSeconds - testCanonicalMicroStepSeconds) < 1.0e-10 &&
        std::abs(rolloverBackDifferenceSeconds) < 1.0e-10 && rolloverAzimuthStepRadians > 0.0 &&
        rolloverAzimuthErrorRadians < 1.0e-11 && centuryToleranceSeconds < 1.0e-6 &&
        deepEpochToleranceSeconds < 1.0e-6 &&
        std::abs(clampedBeforeCenturyQuantum - testCanonicalMicroStepSeconds) < 1.0e-12 &&
        std::abs(snappedAtCenturyQuantum - testCanonicalCenturySeconds) < 1.0e-9 &&
        std::abs(clampedBeforeDeepEpochQuantum - testCanonicalMicroStepSeconds) < 1.0e-12 &&
        std::abs(snappedAtDeepEpochQuantum - testCanonicalMillenniumSeconds) < 1.0e-9 &&
        millenniumAlignmentToleranceSeconds > 0.0 && millenniumAlignmentToleranceSeconds < 0.1;

    requireSimulationCondition(
        failureCount, allEpochsTickAndAzimuthValid && splitAndToleranceChecksValid,
        "#132: Split SimulationClock advances exact 1.0000 s over 60x(1/60s) with monotonic solar azimuth & arc starts "
        "at 0, 1 My, 9 My, and 4.5 Gyr, and clock-derived tolerances preserve sub-tick boundaries");

    // Verify 4.5 Gyr sub-ULP authority: scalar projection collapses [-1 s, 0 s, +0.25 s, -0.5 s] to one 16 s ULP,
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
    const time::SimulationClock crossEpochStart{generationEnd.epochSeconds, 8.0};
    const time::SimulationClock crossEpochEnd{generationEnd.epochSeconds + 16.0, -std::nextafter(8.0, 0.0)};
    const double crossEpochDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds(crossEpochEnd, crossEpochStart);
    const double midpointEpochDifferenceSeconds =
        time::computeSimulationClockDifferenceSeconds({generationEnd.epochSeconds, -8.0}, {1.0, 0.0});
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
        midpointEpochDifferenceSeconds == generationEnd.epochSeconds - 16.0 &&
        time::areSimulationClocksEqual(extremeCancelAdvance, {doubleMaximum, 0.0}) &&
        !chronology::planPlanetAdvance({positiveInfinity, 0.0}, 10.0) &&
        !chronology::planPlanetAdvance({quietNan, 0.0}, generationEnd.epochSeconds);
    requireSimulationCondition(
        failureCount,
        scalarProjectionCollapsesAroundBoundary && splitAuthorityPreservedAroundBoundary &&
            nonFiniteAndCrossEpochGuardsValid,
        "Split SimulationClock preserves exact sub-16s ordering, cross-epoch cancellation, non-finite rejection, and "
        "clamping at 4.5 Gyr");

    return failureCount;
}

} // namespace derivean::simulation::test
