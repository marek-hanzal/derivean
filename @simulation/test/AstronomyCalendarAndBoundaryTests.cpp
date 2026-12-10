#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runAstronomyCalendarAndBoundaryTests() {
    int failureCount = 0;

    // 1. Mean solar calendar from young post-impact day (~5.2 h) to modern 24 h day and trillion-day precision.
    {
        const astronomy::PlanetaryOrbitConfiguration reference{};
        const auto young = astronomy::evaluatePlanetaryAstronomy(reference, 0.0);
        auto modernReference = reference;
        modernReference.initialEpochAgeSeconds = reference.tidalCalibrationHorizonSeconds;
        const auto modern = astronomy::evaluatePlanetaryAstronomy(modernReference, 0.0);
        const auto noon = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays);
        const auto easternTime = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays, 90.0);
        const auto westernTime = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays, -90.0);
        const auto midnight = astronomy::computeMeanSolarCalendar({0.5, 0.0});
        const auto deepBeforeMidnight = astronomy::computeMeanSolarCalendar({1'000'000'000'000.5, -0.5 / 86400.0});
        const auto deepAfterMidnight = astronomy::computeMeanSolarCalendar({1'000'000'000'000.5, 0.5 / 86400.0});
        requireSimulationCondition(
            failureCount,
            young.solarDaySeconds > 5.1 * 3600 && young.solarDaySeconds < 5.3 * 3600 &&
                std::abs(modern.solarDaySeconds - 86400.0) < 1.0,
            "The same spin model gives a roughly 5.2 hour day after Theia and a 24 hour day at modern age");
        requireSimulationCondition(
            failureCount,
            noon.dayNumber == 1 && noon.secondOfDay == 43200 && easternTime.secondOfDay == 64800 &&
                westernTime.secondOfDay == 21600 && midnight.dayNumber == 2 && midnight.secondOfDay == 0 &&
                deepBeforeMidnight.dayNumber == 1'000'000'000'001 && deepBeforeMidnight.secondOfDay == 86399 &&
                deepAfterMidnight.dayNumber == 1'000'000'000'002 && deepAfterMidnight.secondOfDay == 0,
            "Post-impact calendar keeps Greenwich noon, east-positive longitude and midnight at a trillion days");
    }

    // 2. Generation boundary clamping, Gregorian year 0000 start on 21 Dec, and continuous lunar/solar sky.
    {
        const auto boundary = chronology::planetGenerationEnd;
        const auto before = time::advanceSimulationClock(boundary, -0.125);
        const auto overshoot = chronology::planPlanetAdvance(before, 10.0e9 * chronology::secondsPerJulianYear);
        const auto exactlyRemaining = chronology::planPlanetAdvance(before, 0.125);
        const auto firstDate = chronology::readPlanetCalendarDate(boundary);
        const auto justBeforeMidnight = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, chronology::secondsPerJulianDay - 0.001));
        const auto leapDay = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 1165 * chronology::secondsPerJulianDay));
        const auto secondYear = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 11 * chronology::secondsPerJulianDay));
        const auto fullCycle = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 146097 * chronology::secondsPerJulianDay));
        const auto midnightCenturiesLater =
            time::advanceSimulationClock(boundary, 3 * 146097 * chronology::secondsPerJulianDay);
        const auto justBeforeThatMidnight =
            chronology::readPlanetCalendarDate(time::advanceSimulationClock(midnightCenturiesLater, -1.0e-6));
        requireSimulationCondition(
            failureCount,
            overshoot && time::areSimulationClocksEqual(*overshoot, boundary) && exactlyRemaining &&
                time::areSimulationClocksEqual(*exactlyRemaining, boundary) &&
                !chronology::readPlanetCalendarDate(before) && firstDate && firstDate->year == 0 &&
                firstDate->month == 12 && firstDate->dayOfMonth == 21 && firstDate->secondOfDay == 0 &&
                justBeforeMidnight && justBeforeMidnight->dayOfMonth == 21 &&
                justBeforeMidnight->secondOfDay == 86399 && leapDay && leapDay->year == 4 && leapDay->month == 2 &&
                leapDay->dayOfMonth == 29 && secondYear && secondYear->year == 1 && secondYear->month == 1 &&
                secondYear->dayOfMonth == 1 && fullCycle && fullCycle->year == 400 && fullCycle->month == 12 &&
                fullCycle->dayOfMonth == 21 && justBeforeThatMidnight && justBeforeThatMidnight->year == 1200 &&
                justBeforeThatMidnight->month == 12 && justBeforeThatMidnight->dayOfMonth == 20 &&
                justBeforeThatMidnight->secondOfDay == 86399 &&
                chronology::planPlanetAdvance(boundary, chronology::maximumLiveAdvanceSeconds) &&
                !chronology::planPlanetAdvance(boundary, chronology::maximumLiveAdvanceSeconds + 1.0),
            "Planet generation clamps to the exact split-clock boundary and enables a Gregorian calendar in year 0000");

        const auto gameOrbit = astronomy::makePostImpactOrbitConfiguration();
        const auto lateGeneration = time::makeSimulationClock(4.4e9 * chronology::secondsPerJulianYear);
        const auto generationGoal =
            chronology::planPlanetAdvance(lateGeneration, 10.0e9 * chronology::secondsPerJulianYear);
        const auto liveGoal = chronology::planPlanetAdvance(boundary, 64.125);
        const auto intermediate = chronology::nextPlanetAdvancePublication(boundary, *liveGoal);
        const auto final = chronology::nextPlanetAdvancePublication(intermediate, *liveGoal);
        requireSimulationCondition(
            failureCount,
            generationGoal &&
                time::areSimulationClocksEqual(
                    chronology::nextPlanetAdvancePublication(lateGeneration, *generationGoal), boundary) &&
                time::computeSimulationClockDifferenceSeconds(intermediate, boundary) == 60.0 &&
                time::computeSimulationClockDifferenceSeconds(final, intermediate) == 4.125,
            "Fast-forward publishes a regular intermediate sky and stops at the exact fractional endpoint");

        const auto boundarySky = astronomy::evaluatePlanetSkyAstronomy(gameOrbit, boundary);
        const auto priorSky = astronomy::evaluatePlanetSkyAstronomy(gameOrbit, before);
        const auto nextSky =
            astronomy::evaluatePlanetSkyAstronomy(gameOrbit, time::advanceSimulationClock(boundary, 0.125));
        requireSimulationCondition(
            failureCount,
            std::abs(boundarySky.planet.earthMoonDistanceMeters - 384'400'000.0) < 0.01 &&
                std::abs(boundarySky.planet.solarDeclinationRadians + gameOrbit.axialObliquityRadians) < 1.0e-12 &&
                astronomy::evaluatePlanetaryAstronomy(
                    gameOrbit, time::advanceSimulationClock(boundary, 182.0 * chronology::secondsPerJulianDay))
                        .solarDeclinationRadians > 0.40 &&
                math::computeDotProduct(priorSky.planet.sunDirectionUnit, nextSky.planet.sunDirectionUnit) >
                    0.999999999 &&
                math::computeDotProduct(math::normalizeVector(priorSky.moon.earthCenteredPositionMeters),
                                        math::normalizeVector(nextSky.moon.earthCenteredPositionMeters)) > 0.999999999,
            "The generation boundary has solstice sunlight and continuous lunar and solar directions");
    }

    // 3. #185: Constant rotation and zero obliquity give a signed, linear solar hour-angle sweep in both directions.
    {
        astronomy::PlanetaryOrbitConfiguration orbit{};
        orbit.enableTidalSpinEvolution = false;
        orbit.axialObliquityRadians = 0.0;
        orbit.orbitalPeriodSeconds = 86400.0;
        orbit.initialSpinPhaseRadians = 0.125;
        const double orbitalAngularSpeedRadiansPerSecond = testTwoPiRadians / orbit.orbitalPeriodSeconds;
        const double solarDayDurationSeconds = 2.0 * orbit.orbitalPeriodSeconds;
        const double intervalSeconds = 2.25 * solarDayDurationSeconds;
        constexpr double angleToleranceRadians = 1.0e-12;
        bool passed = true;
        for (const double direction : std::array{-1.0, 1.0}) {
            orbit.presentSiderealAngularVelocityRadiansPerSecond =
                (1.0 + 0.5 * direction) * orbitalAngularSpeedRadiansPerSecond;
            const auto start = astronomy::evaluatePlanetaryAstronomy(orbit, 0.0);
            const auto end = astronomy::evaluatePlanetaryAstronomy(orbit, intervalSeconds);
            const auto arc = astronomy::computeSolarIntervalArcParameters(orbit, 0.0, intervalSeconds);
            const double expectedEndRadians =
                std::remainder(arc.startSubsolarWestRadians + arc.totalDeltaHourAngleRadians, testTwoPiRadians);
            passed = passed &&
                     std::abs(arc.totalDeltaHourAngleRadians - direction * 2.25 * testTwoPiRadians) <
                         angleToleranceRadians &&
                     arc.fullSolarDayCount == 2.0 &&
                     std::abs(arc.remainderDeltaHourAngleRadians - 0.25 * testTwoPiRadians) < angleToleranceRadians &&
                     std::abs(expectedEndRadians - end.wrappedSubsolarWestAngleRadians) < angleToleranceRadians &&
                     std::abs(start.solarDaySeconds / solarDayDurationSeconds - 1.0) < 1.0e-12;
        }
        requireSimulationCondition(
            failureCount, passed,
            "#185: both solar-day directions preserve the endpoint, elapsed duration, full days and remainder");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
