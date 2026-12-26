#pragma once

#include "SimulationTestSupport.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "planet-calendar/fn/ReadLocalPlanetCalendarDate.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

inline void runLocalPlanetCalendarAndMidnightAlignmentTests(int& failureCount) {
    const bool offsetsExact =
        chronology::computeUtcOffsetHoursFromLongitude(0.0) == 0 &&
        chronology::computeUtcOffsetHoursFromLongitude(-0.0) == 0 &&
        chronology::computeUtcOffsetHoursFromLongitude(7.49) == 0 &&
        chronology::computeUtcOffsetHoursFromLongitude(7.5) == 1 &&
        chronology::computeUtcOffsetHoursFromLongitude(-7.5) == -1 &&
        chronology::computeUtcOffsetHoursFromLongitude(15.0) == 1 &&
        chronology::computeUtcOffsetHoursFromLongitude(174.17) == 12 &&
        chronology::computeUtcOffsetHoursFromLongitude(180.0) == 12 &&
        chronology::computeUtcOffsetHoursFromLongitude(-75.0) == -5 &&
        chronology::computeUtcOffsetHoursFromLongitude(-180.0) == -12 &&
        chronology::computeUtcOffsetHoursFromLongitude(195.0) == -11 &&
        chronology::computeUtcOffsetHoursFromLongitude(std::numeric_limits<double>::quiet_NaN()) == 0;
    requireSimulationCondition(failureCount, offsetsExact,
                               "Longitude-to-UTC timezone offsets span UTC-12..UTC+12 cleanly with zero normalization");

    const auto boundary = chronology::planetGenerationEnd;
    const auto justBeforeBoundary = time::advanceSimulationClock(boundary, -1.0);
    const auto localAtZero = chronology::readLocalPlanetCalendarDate(boundary, 0.0);
    const auto localEastOne = chronology::readLocalPlanetCalendarDate(boundary, 15.0);
    const auto localWestFive = chronology::readLocalPlanetCalendarDate(boundary, -75.0);
    const auto localWestTwelve = chronology::readLocalPlanetCalendarDate(boundary, -180.0);
    const auto newYearForward = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary, 10.0 * chronology::secondsPerJulianDay + 22.0 * 3600.0), 45.0);
    const auto newYearBackward = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary, 11.0 * chronology::secondsPerJulianDay + 3600.0), -45.0);
    const auto leapDayRollover = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary, 1164.0 * chronology::secondsPerJulianDay + 22.0 * 3600.0), 45.0);
    // 21 Dec 0400 is +146097 days; 0400 is a leap year (366 days), so 1 Jan 0400 is +(146097 - 366 + 11) days.
    const auto cycleBackward = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary, (146097.0 - 366.0 + 11.0) * chronology::secondsPerJulianDay + 3600.0),
        -75.0);
    const auto cycleForward = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary,
                                     (146097.0 - 366.0 + 10.0) * chronology::secondsPerJulianDay + 22.0 * 3600.0),
        75.0);
    const auto deepLocal = chronology::readLocalPlanetCalendarDate(
        time::advanceSimulationClock(boundary, 300.0e6 * chronology::secondsPerJulianYear), 120.0);

    const bool localDatesExact =
        !chronology::readLocalPlanetCalendarDate(justBeforeBoundary, 180.0).has_value() &&
        !chronology::readLocalPlanetCalendarDate(time::makeSimulationClock(500.0e6 * chronology::secondsPerJulianYear),
                                                 180.0)
             .has_value() &&
        localAtZero && localAtZero->utcOffsetHours == 0 && localAtZero->localDate.year == 0 &&
        localAtZero->localDate.month == 12U && localAtZero->localDate.dayOfMonth == 21U &&
        localAtZero->localDate.secondOfDay == 0 && localEastOne && localEastOne->utcOffsetHours == 1 &&
        localEastOne->localDate.dayOfMonth == 21U && localEastOne->localDate.secondOfDay == 3600 && localWestFive &&
        localWestFive->utcOffsetHours == -5 && localWestFive->localDate.year == 0 &&
        localWestFive->localDate.month == 12U && localWestFive->localDate.dayOfMonth == 20U &&
        localWestFive->localDate.secondOfDay == 68400 && localWestTwelve && localWestTwelve->utcOffsetHours == -12 &&
        localWestTwelve->localDate.dayOfMonth == 20U && localWestTwelve->localDate.secondOfDay == 43200 &&
        newYearForward && newYearForward->localDate.year == 1 && newYearForward->localDate.month == 1U &&
        newYearForward->localDate.dayOfMonth == 1U && newYearForward->localDate.secondOfDay == 3600 &&
        newYearBackward && newYearBackward->localDate.year == 0 && newYearBackward->localDate.month == 12U &&
        newYearBackward->localDate.dayOfMonth == 31U && newYearBackward->localDate.secondOfDay == 79200 &&
        leapDayRollover && leapDayRollover->localDate.year == 4 && leapDayRollover->localDate.month == 2U &&
        leapDayRollover->localDate.dayOfMonth == 29U && leapDayRollover->localDate.secondOfDay == 3600 &&
        cycleBackward && cycleBackward->localDate.year == 399 && cycleBackward->localDate.month == 12U &&
        cycleBackward->localDate.dayOfMonth == 31U && cycleBackward->localDate.secondOfDay == 72000 && cycleForward &&
        cycleForward->localDate.year == 400 && cycleForward->localDate.month == 1U &&
        cycleForward->localDate.dayOfMonth == 1U && cycleForward->localDate.secondOfDay == 10800 &&
        deepLocal.has_value() && deepLocal->utcOffsetHours == 8;
    requireSimulationCondition(failureCount, localDatesExact,
                               "Local Gregorian dates roll over across day, leap-day, year, and 400-year boundaries "
                               "and stay absent below 4.568 Gyr");

    const auto orbit = astronomy::makeInitialOrbitConfiguration();
    const auto halfSecondBeforeBoundary = time::advanceSimulationClock(boundary, -0.5);
    const auto beforeMidnightState = astronomy::evaluatePlanetaryAstronomy(orbit, halfSecondBeforeBoundary);
    const auto midnightState = astronomy::evaluatePlanetaryAstronomy(orbit, boundary);
    const auto oneSecondAfterMidnightState =
        astronomy::evaluatePlanetaryAstronomy(orbit, time::advanceSimulationClock(boundary, 1.0));
    const auto sunriseState =
        astronomy::evaluatePlanetaryAstronomy(orbit, time::advanceSimulationClock(boundary, 21600.0));
    const auto noonState =
        astronomy::evaluatePlanetaryAstronomy(orbit, time::advanceSimulationClock(boundary, 43200.0));
    const int beforeSecond =
        astronomy::computeMeanSolarCalendar(beforeMidnightState.elapsedMeanSolarDays, 0.0).secondOfDay;
    const int midnightSecond = astronomy::computeMeanSolarCalendar(midnightState.elapsedMeanSolarDays, 0.0).secondOfDay;
    const int afterSecond =
        astronomy::computeMeanSolarCalendar(oneSecondAfterMidnightState.elapsedMeanSolarDays, 0.0).secondOfDay;
    const int eastSixSecond = astronomy::computeMeanSolarCalendar(midnightState.elapsedMeanSolarDays, 90.0).secondOfDay;
    const int westFiveSecond =
        astronomy::computeMeanSolarCalendar(midnightState.elapsedMeanSolarDays, -75.0).secondOfDay;
    if (currentTest.verbose) {
        std::printf("[local-calendar] before=%ds midnight=%ds after=%ds east90=%ds west75=%ds "
                    "sunMidnight=(%.4f,%.4f,%.4f) sunSunrise=(%.4f,%.4f,%.4f) sunNoon=(%.4f,%.4f,%.4f)\n",
                    beforeSecond, midnightSecond, afterSecond, eastSixSecond, westFiveSecond,
                    midnightState.sunDirectionUnit.coordinateX, midnightState.sunDirectionUnit.coordinateY,
                    midnightState.sunDirectionUnit.coordinateZ, sunriseState.sunDirectionUnit.coordinateX,
                    sunriseState.sunDirectionUnit.coordinateY, sunriseState.sunDirectionUnit.coordinateZ,
                    noonState.sunDirectionUnit.coordinateX, noonState.sunDirectionUnit.coordinateY,
                    noonState.sunDirectionUnit.coordinateZ);
    }
    const bool midnightAligned =
        beforeSecond == 86399 && midnightSecond == 0 && afterSecond == 1 && eastSixSecond == 21600 &&
        westFiveSecond == 68400 && midnightState.sunDirectionUnit.coordinateX < -0.90 &&
        sunriseState.sunDirectionUnit.coordinateZ < -0.90 && noonState.sunDirectionUnit.coordinateX > 0.90 &&
        std::abs(noonState.sunDirectionUnit.coordinateZ) < 0.02;
    requireSimulationCondition(failureCount, midnightAligned,
                               "21 Dec 0000 00:00 UTC aligns continuously with prime-meridian solar midnight");
}

} // namespace derivean::simulation::test
