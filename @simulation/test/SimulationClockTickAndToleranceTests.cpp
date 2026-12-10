#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/type/SimulationClock.hpp"

#include <array>
#include <cmath>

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

    return failureCount;
}

} // namespace derivean::simulation::test
