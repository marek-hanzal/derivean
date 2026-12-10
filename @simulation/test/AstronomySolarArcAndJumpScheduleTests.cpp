#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {

int runAstronomySolarArcAndJumpScheduleTests() {
    int failureCount = 0;

    // 1. Canonical macro-step quantum decomposition and GPU solar-arc uniform parameter invariants (#79, #80).
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const bool macroQuantaValid =
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 0.0) == 0.0 &&
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, -10.0) == 0.0 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 300.0) - 300.0) <
                1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 301.0) - 301.0) <
                1.0e-12 &&
            std::abs(
                astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, testQuarterDaySeconds) -
                testQuarterDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, testFullDaySeconds) -
                     testQuarterDaySeconds) < 1.0e-12 &&
            std::abs(
                astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 10.0 * testFullDaySeconds) -
                testFullDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0,
                                                                        365.25 * testFullDaySeconds) -
                     testCanonicalMonthSeconds) < 1.0e-12;

        astronomy::PlanetaryOrbitConfiguration disabledSolarConfiguration = orbitConfiguration;
        disabledSolarConfiguration.enableSolarInsolation = false;
        const auto disabledArc = astronomy::computeSolarIntervalArcParameters(disabledSolarConfiguration, 0.0, 3600.0);
        const auto zeroDeltaArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 0.0);

        const auto arc300 = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 300.0);
        const auto arc301 = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 301.0);
        const bool continuousAcross300Seconds =
            std::abs(arc301.totalDeltaHourAngleRadians / arc300.totalDeltaHourAngleRadians - (301.0 / 300.0)) <
                1.0e-6 &&
            std::abs(arc301.deltaOrbitalLongitudeRadians / arc300.deltaOrbitalLongitudeRadians - (301.0 / 300.0)) <
                1.0e-12;

        const double probeDurationsSeconds[] = {
            testCanonicalMicroStepSeconds, 300.0,
            testQuarterDaySeconds,         testFullDaySeconds,
            testCanonicalMonthSeconds,     1.5 * orbitConfiguration.orbitalPeriodSeconds};
        bool decompositionValid = true;
        for (const double durationSeconds : probeDurationsSeconds) {
            const auto arc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 12345.0, durationSeconds);
            const double reconstructedTotal =
                arc.fullSolarDayCount * testTwoPiRadians + arc.remainderDeltaHourAngleRadians;
            const bool wrappedBoundsValid = arc.startOrbitalLongitudeRadians > -std::numbers::pi &&
                                            arc.startOrbitalLongitudeRadians <= std::numbers::pi &&
                                            arc.startSubsolarWestRadians > -std::numbers::pi &&
                                            arc.startSubsolarWestRadians <= std::numbers::pi;
            if (!wrappedBoundsValid || arc.remainderDeltaHourAngleRadians < 0.0 ||
                arc.remainderDeltaHourAngleRadians >= testTwoPiRadians ||
                std::abs(reconstructedTotal - arc.totalDeltaHourAngleRadians) > 1.0e-10) {
                decompositionValid = false;
            }
        }

        const auto fullDayArc =
            astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, testFullDaySeconds);
        double splitDayDeltaHourAngleSum = 0.0;
        double splitDayDeltaLongitudeSum = 0.0;
        for (int intervalIndex = 0; intervalIndex < 288; ++intervalIndex) {
            const auto sliceArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, static_cast<double>(intervalIndex) * 300.0, 300.0);
            splitDayDeltaHourAngleSum += sliceArc.totalDeltaHourAngleRadians;
            splitDayDeltaLongitudeSum += sliceArc.deltaOrbitalLongitudeRadians;
        }
        const double dayAdditivityError =
            std::max(std::abs(splitDayDeltaHourAngleSum - fullDayArc.totalDeltaHourAngleRadians) /
                         fullDayArc.totalDeltaHourAngleRadians,
                     std::abs(splitDayDeltaLongitudeSum - fullDayArc.deltaOrbitalLongitudeRadians) /
                         fullDayArc.deltaOrbitalLongitudeRadians);

        astronomy::PlanetaryOrbitConfiguration springEquinoxConfiguration = orbitConfiguration;
        const double halfMonthLongitudeRadians =
            std::numbers::pi * testCanonicalMonthSeconds / springEquinoxConfiguration.orbitalPeriodSeconds;
        springEquinoxConfiguration.initialOrbitalLongitudeRadians = -halfMonthLongitudeRadians;
        const auto equinoxMonthArc =
            astronomy::computeSolarIntervalArcParameters(springEquinoxConfiguration, 0.0, testCanonicalMonthSeconds);
        double splitMonthDeltaHourAngleSum = 0.0;
        double splitMonthDeltaLongitudeSum = 0.0;
        for (int dayIndex = 0; dayIndex < 30; ++dayIndex) {
            const auto daySlice = astronomy::computeSolarIntervalArcParameters(
                springEquinoxConfiguration, static_cast<double>(dayIndex) * testFullDaySeconds, testFullDaySeconds);
            splitMonthDeltaHourAngleSum += daySlice.totalDeltaHourAngleRadians;
            splitMonthDeltaLongitudeSum += daySlice.deltaOrbitalLongitudeRadians;
        }
        const auto finalSlice =
            astronomy::computeSolarIntervalArcParameters(springEquinoxConfiguration, 30.0 * testFullDaySeconds,
                                                         testCanonicalMonthSeconds - 30.0 * testFullDaySeconds);
        splitMonthDeltaHourAngleSum += finalSlice.totalDeltaHourAngleRadians;
        splitMonthDeltaLongitudeSum += finalSlice.deltaOrbitalLongitudeRadians;
        const double monthAdditivityError =
            std::max(std::abs(splitMonthDeltaHourAngleSum - equinoxMonthArc.totalDeltaHourAngleRadians) /
                         equinoxMonthArc.totalDeltaHourAngleRadians,
                     std::abs(splitMonthDeltaLongitudeSum - equinoxMonthArc.deltaOrbitalLongitudeRadians) /
                         equinoxMonthArc.deltaOrbitalLongitudeRadians);

        const double lateEpochSeconds = 4.5e9 * testSecondsPerSiderealYear;
        const auto lateFrameArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, lateEpochSeconds,
                                                                               testCanonicalMicroStepSeconds);
        const auto lateInstantState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, lateEpochSeconds);
        const double expectedLateFrameHourAngle =
            (testTwoPiRadians / lateInstantState.solarDaySeconds) * testCanonicalMicroStepSeconds;
        const double lateFrameRelativeError =
            std::abs(lateFrameArc.totalDeltaHourAngleRadians - expectedLateFrameHourAngle) / expectedLateFrameHourAngle;

        requireSimulationCondition(
            failureCount,
            macroQuantaValid && disabledArc.solarConstantWattsPerSquareMeter == 0.0 &&
                disabledArc.totalDeltaHourAngleRadians == 0.0 && zeroDeltaArc.solarConstantWattsPerSquareMeter == 0.0 &&
                continuousAcross300Seconds && decompositionValid && dayAdditivityError < 1.0e-11 &&
                monthAdditivityError < 1.0e-11 &&
                std::abs(equinoxMonthArc.startOrbitalLongitudeRadians + halfMonthLongitudeRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.deltaOrbitalLongitudeRadians - 2.0 * halfMonthLongitudeRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.midpointDeclinationRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.sineAxialObliquity - std::sin(orbitConfiguration.axialObliquityRadians)) <
                    1.0e-12 &&
                lateFrameRelativeError < 0.01,
            "#79/#80: Canonical macro quanta and computeSolarIntervalArcParameters satisfy continuity, additivity, "
            "equinox geometry, and 4.5 Gyr precision");
    }

    // 2. Canonical jumps retain the epoch quanta and drain any remainder to the target (#196).
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const auto traceDiscreteStepSequence = [&](double totalDurationSeconds, double startElapsedSeconds = 0.0) {
            std::vector<double> stepSizesSeconds;
            double elapsedSeconds = startElapsedSeconds;
            double remainingSeconds = totalDurationSeconds;
            while (remainingSeconds > 1.0e-6) {
                const double stepSeconds = astronomy::computeCanonicalMacroStepQuantumSeconds(
                    orbitConfiguration, elapsedSeconds, remainingSeconds);
                if (stepSeconds <= 0.0) {
                    stepSizesSeconds.clear();
                    return stepSizesSeconds;
                }
                stepSizesSeconds.push_back(stepSeconds);
                elapsedSeconds += stepSeconds;
                remainingSeconds -= stepSeconds;
            }
            return stepSizesSeconds;
        };

        const auto steps100Years = traceDiscreteStepSequence(100.0 * testCanonicalJulianYearSeconds);
        const auto steps1Kiloyear = traceDiscreteStepSequence(1000.0 * testCanonicalJulianYearSeconds);
        const auto steps100Kiloyears = traceDiscreteStepSequence(100000.0 * testCanonicalJulianYearSeconds);
        const auto steps1Megayear = traceDiscreteStepSequence(1000000.0 * testCanonicalJulianYearSeconds);
        const auto stepsDeepCentury =
            traceDiscreteStepSequence(testCanonicalCenturySeconds, 11000.0 * testCanonicalJulianYearSeconds);
        const auto stepsAcrossDeepBoundary =
            traceDiscreteStepSequence(1101.0 * testCanonicalJulianYearSeconds, 9999.0 * testCanonicalJulianYearSeconds);
        const auto stepsAcrossCenturyBoundary =
            traceDiscreteStepSequence(testCanonicalCenturySeconds, testCanonicalCenturySeconds - 1000.0);

        const auto singleTenKiloyearArc = astronomy::computeSolarIntervalArcParameters(
            orbitConfiguration, 0.0, 10.0 * testCanonicalMillenniumSeconds);
        double splitTenKiloyearHourAngleSum = 0.0;
        double splitTenKiloyearLongitudeSum = 0.0;
        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            const auto millenniumArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, static_cast<double>(stepIndex) * testCanonicalMillenniumSeconds,
                testCanonicalMillenniumSeconds);
            splitTenKiloyearHourAngleSum += millenniumArc.totalDeltaHourAngleRadians;
            splitTenKiloyearLongitudeSum += millenniumArc.deltaOrbitalLongitudeRadians;
        }
        const double geologicalAdditivityError =
            std::max(std::abs(splitTenKiloyearHourAngleSum - singleTenKiloyearArc.totalDeltaHourAngleRadians) /
                         singleTenKiloyearArc.totalDeltaHourAngleRadians,
                     std::abs(splitTenKiloyearLongitudeSum - singleTenKiloyearArc.deltaOrbitalLongitudeRadians) /
                         singleTenKiloyearArc.deltaOrbitalLongitudeRadians);

        requireSimulationCondition(
            failureCount,
            steps100Years.size() == 1200U && steps1Kiloyear.size() == 1209U && steps100Kiloyears.size() == 1389U &&
                steps1Megayear.size() == 2289U &&
                stepsDeepCentury == std::vector<double>{testCanonicalCenturySeconds} &&
                stepsAcrossDeepBoundary == std::vector<double>{testCanonicalJulianYearSeconds,
                                                               testCanonicalMillenniumSeconds,
                                                               testCanonicalCenturySeconds} &&
                !stepsAcrossCenturyBoundary.empty() && stepsAcrossCenturyBoundary.front() == 1000.0 &&
                *std::max_element(stepsAcrossCenturyBoundary.begin(), stepsAcrossCenturyBoundary.end()) ==
                    testCanonicalMonthSeconds &&
                std::accumulate(stepsAcrossCenturyBoundary.begin(), stepsAcrossCenturyBoundary.end(), 0.0) ==
                    testCanonicalCenturySeconds &&
                geologicalAdditivityError < 1.0e-11,
            "#196: Exact jump targets across epochs and 10ky solar arc additivity");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
