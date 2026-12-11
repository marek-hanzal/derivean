#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <array>
#include <cmath>
#include <limits>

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
        const double oneYearStep =
            chronology::computeLiveTimelapsePublicationStepSeconds(chronology::secondsPerJulianYear);
        const auto oneYearGoal = chronology::planPlanetAdvance(boundary, chronology::secondsPerJulianYear);
        int oneYearFrames = 0;
        time::SimulationClock timelapseCursor = boundary;
        while (oneYearGoal && time::compareSimulationClocks(timelapseCursor, *oneYearGoal) < 0 && oneYearFrames < 200) {
            timelapseCursor = chronology::nextPlanetAdvancePublication(timelapseCursor, *oneYearGoal, oneYearStep);
            ++oneYearFrames;
        }
        constexpr double justOverThreeHoursSeconds = 10'801.0;
        const double justOverThreeHoursStep =
            chronology::computeLiveTimelapsePublicationStepSeconds(justOverThreeHoursSeconds);
        const auto justOverThreeHoursGoal = chronology::planPlanetAdvance(boundary, justOverThreeHoursSeconds);
        int justOverThreeHoursFrames = 0;
        double lastJustOverThreeHoursDelta = 0.0;
        time::SimulationClock justOverThreeHoursCursor = boundary;
        while (justOverThreeHoursGoal &&
               time::compareSimulationClocks(justOverThreeHoursCursor, *justOverThreeHoursGoal) < 0 &&
               justOverThreeHoursFrames < 200) {
            const auto next = chronology::nextPlanetAdvancePublication(justOverThreeHoursCursor,
                                                                       *justOverThreeHoursGoal, justOverThreeHoursStep);
            lastJustOverThreeHoursDelta = time::computeSimulationClockDifferenceSeconds(next, justOverThreeHoursCursor);
            justOverThreeHoursCursor = next;
            ++justOverThreeHoursFrames;
        }
        requireSimulationCondition(
            failureCount,
            generationGoal &&
                time::areSimulationClocksEqual(
                    chronology::nextPlanetAdvancePublication(lateGeneration, *generationGoal), boundary) &&
                time::computeSimulationClockDifferenceSeconds(intermediate, boundary) == 60.0 &&
                time::computeSimulationClockDifferenceSeconds(final, intermediate) == 4.125 && oneYearGoal &&
                oneYearFrames == chronology::maximumLiveTimelapsePublicationFrames &&
                time::areSimulationClocksEqual(timelapseCursor, *oneYearGoal) && justOverThreeHoursGoal &&
                justOverThreeHoursFrames == chronology::maximumLiveTimelapsePublicationFrames &&
                std::abs(lastJustOverThreeHoursDelta - justOverThreeHoursStep) < 1.0e-6 &&
                time::areSimulationClocksEqual(justOverThreeHoursCursor, *justOverThreeHoursGoal),
            "Fast-forward publishes a steady uniform timelapse (60 s minimum, exact 180 frames above 3 h through +1 "
            "yr) and stops at the exact endpoint");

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
            const double expectedEndRadians = std::remainder(
                start.wrappedSubsolarWestAngleRadians + direction * 2.25 * testTwoPiRadians, testTwoPiRadians);
            passed = passed &&
                     std::abs(expectedEndRadians - end.wrappedSubsolarWestAngleRadians) < angleToleranceRadians &&
                     std::abs(start.solarDaySeconds / solarDayDurationSeconds - 1.0) < 1.0e-12;
        }
        requireSimulationCondition(
            failureCount, passed,
            "#185: both solar-day directions preserve the exact wrapped subsolar angle and solar day duration");
    }

    // 4. Exact 1-second Gregorian midnight rollover past 2^53 s (4.5 Gyr + 300 Myr), negative lowPart solar-calendar
    // midnight guard, and prime-meridian geographic tangent basis at both poles.
    {
        const time::SimulationClock deepEpoch =
            time::advanceSimulationClock(chronology::planetGenerationEnd, 300.0e6 * chronology::secondsPerJulianYear);
        const auto deepDate = chronology::readPlanetCalendarDate(deepEpoch);
        const double secondsToNextMidnight =
            chronology::secondsPerJulianDay - (deepDate ? static_cast<double>(deepDate->secondOfDay) : 0.0);
        const auto oneSecondBeforeMidnight =
            chronology::readPlanetCalendarDate(time::advanceSimulationClock(deepEpoch, secondsToNextMidnight - 1.0));
        const auto exactMidnight =
            chronology::readPlanetCalendarDate(time::advanceSimulationClock(deepEpoch, secondsToNextMidnight));
        // Split clock at planetGenerationEnd + 86400 s - 2^-38 s and + 43200 s - 2^-38 s must stay at 23:59:59 and
        // 11:59:59 on Dec 21 without rounding up to the next second or rolling midnight early.
        const auto tinyBeforeMidnight = chronology::readPlanetCalendarDate(time::advanceSimulationClock(
            time::advanceSimulationClock(chronology::planetGenerationEnd, chronology::secondsPerJulianDay),
            -std::ldexp(1.0, -38)));
        const auto tinyBeforeNoon = chronology::readPlanetCalendarDate(
            time::makeSimulationClock(chronology::planetGenerationEnd.epochSeconds + 43200.0, -std::ldexp(1.0, -38)));
        const auto ultraDeepBeforeMidnight = chronology::readPlanetCalendarDate(
            time::makeSimulationClock(0x1.2bd261b3d7f6cp+69, -0x1.3a00000000001p+14));
        const bool deepCalendarExact =
            deepDate.has_value() && oneSecondBeforeMidnight.has_value() && exactMidnight.has_value() &&
            oneSecondBeforeMidnight->secondOfDay == 86399U && exactMidnight->secondOfDay == 0U &&
            exactMidnight->dayOfMonth != oneSecondBeforeMidnight->dayOfMonth && tinyBeforeMidnight.has_value() &&
            tinyBeforeMidnight->year == 0 && tinyBeforeMidnight->month == 12U &&
            tinyBeforeMidnight->dayOfMonth == 21U && tinyBeforeMidnight->secondOfDay == 86399U &&
            tinyBeforeNoon.has_value() && tinyBeforeNoon->year == 0 && tinyBeforeNoon->month == 12U &&
            tinyBeforeNoon->dayOfMonth == 21U && tinyBeforeNoon->secondOfDay == 43199U &&
            ultraDeepBeforeMidnight.has_value() && ultraDeepBeforeMidnight->secondOfDay == 86399U;

        // Negative sub-picosecond lowPart at exact local noon+0.5, sub-step nextafter(0.5,0) + 2^-56 near midnight,
        // exact non-dyadic longitude (3 deg -> 720 s), negative multi-day lowPart, and extreme overflow magnitudes.
        const auto negativeLowBeforeMidnight = astronomy::computeMeanSolarCalendar({0.5, -1.0e-16}, 0.0);
        const auto subHalfStepBeforeMidnight =
            astronomy::computeMeanSolarCalendar({std::nextafter(0.5, 0.0), std::ldexp(1.0, -56)}, 0.0);
        const auto exactThreeDegreesEast = astronomy::computeMeanSolarCalendar({0.5, 0.0}, 3.0);
        const auto negativeMultiDaySolar = astronomy::computeMeanSolarCalendar({0.5, -2.25}, 0.0);
        const auto overflowSolar = astronomy::computeMeanSolarCalendar({1.0e30, 0.0}, 0.0);
        const auto cancellingExtremeLongitudeSolar =
            astronomy::computeMeanSolarCalendar({-std::floor(1.0e25 / 360.0), 0.0}, 1.0e25);
        const auto nonFiniteSolar =
            astronomy::computeMeanSolarCalendar({std::numeric_limits<double>::quiet_NaN(), 0.0}, 0.0);
        const bool solarMidnightGuarded =
            negativeLowBeforeMidnight.dayNumber == 1 && negativeLowBeforeMidnight.secondOfDay == 86399 &&
            subHalfStepBeforeMidnight.dayNumber == 1 && subHalfStepBeforeMidnight.secondOfDay == 86399 &&
            exactThreeDegreesEast.dayNumber == 2 && exactThreeDegreesEast.secondOfDay == 720 &&
            negativeMultiDaySolar.dayNumber == -1 && negativeMultiDaySolar.secondOfDay == 64800 &&
            overflowSolar.dayNumber == 0 && overflowSolar.secondOfDay == 0 &&
            cancellingExtremeLongitudeSolar.dayNumber == 0 && cancellingExtremeLongitudeSolar.secondOfDay == 0 &&
            nonFiniteSolar.dayNumber == 0 && nonFiniteSolar.secondOfDay == 0;

        math::Vector3Double northEast{};
        math::Vector3Double northNorth{};
        math::Vector3Double southEast{};
        math::Vector3Double southNorth{};
        sphere::computeGeographicEastNorthTangents({0.0, 1.0, 0.0}, northEast, northNorth);
        sphere::computeGeographicEastNorthTangents({0.0, -1.0, 0.0}, southEast, southNorth);
        const bool polesConsistent =
            northEast.coordinateX == 0.0 && northEast.coordinateY == 0.0 && northEast.coordinateZ == -1.0 &&
            northNorth.coordinateX == -1.0 && northNorth.coordinateY == 0.0 && northNorth.coordinateZ == 0.0 &&
            southEast.coordinateX == 0.0 && southEast.coordinateY == 0.0 && southEast.coordinateZ == -1.0 &&
            southNorth.coordinateX == 1.0 && southNorth.coordinateY == 0.0 && southNorth.coordinateZ == 0.0;
        requireSimulationCondition(failureCount, deepCalendarExact && solarMidnightGuarded && polesConsistent,
                                   "Deep-epoch 1-second calendar rollover (>2^53 s), negative-lowPart solar midnight "
                                   "guard, and prime-meridian "
                                   "pole tangents hold exactly");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
