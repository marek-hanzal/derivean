// Seasonal day lengths across latitudes, USNO solstice sunrise/sunset shift from the equation of time,
// and the yearly figure-8 Analemma at mean solar noon (USNO / NOAA solar calculation benchmarks).
#include "AstronomyFixture.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Place.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

using namespace derivean;
using namespace derivean::astronomy;
using namespace derivean::sim::astronomytest;

namespace {

// Standard USNO / NOAA horizon threshold: −0.8333° (34' atmospheric refraction + 16' solar semidiameter).
constexpr double HorizonDeg = -0.8333;

// Computes exact daylight duration (hours) and mean-UTC sunrise/sunset (hours from 00:00 UT on `jdUtMidnight`)
// at a given geodetic latitude and 0° longitude. Returns {daylightHours, sunriseHours, sunsetHours}.
struct DaySpan {
    double daylight;
    double sunrise;
    double sunset;
};

DaySpan measureDay(double jdUtMidnight, double latitude) {
    const geometry::Vec3 up = upAt(latitude, 0.0);
    // Convert UT midnight to TT seconds offset from `jdUtMidnight` (skyOn takes TT Julian date).
    const auto heightAtUtSec = [&](double utSec) {
        return sunElevation(skyOn(jdUtMidnight, utSec + DeltaT), up) / Degree;
    };

    // Sample every 10 minutes across the 24h UT day to locate crossings and detect polar day / night.
    constexpr int Steps = 144;
    double prevH = heightAtUtSec(0.0);
    double minH = prevH, maxH = prevH;
    double riseSec = -1.0, setSec = -1.0;
    for (int i = 1; i <= Steps; ++i) {
        const double t0 = (i - 1) * (JulianDay / Steps);
        const double t1 = i * (JulianDay / Steps);
        const double h = heightAtUtSec(t1);
        minH = std::min(minH, h);
        maxH = std::max(maxH, h);
        if (riseSec < 0.0 && prevH < HorizonDeg && h >= HorizonDeg) {
            riseSec = rising(heightAtUtSec, t0, t1 - t0, HorizonDeg);
        } else if (setSec < 0.0 && prevH >= HorizonDeg && h < HorizonDeg) {
            setSec = rising([&](double s) { return -heightAtUtSec(s); }, t0, t1 - t0, -HorizonDeg);
        }
        prevH = h;
    }

    if (riseSec < 0.0 && setSec < 0.0) {
        return {minH >= HorizonDeg ? 24.0 : 0.0, -1.0, -1.0};
    }
    if (riseSec >= 0.0 && setSec >= 0.0) {
        const double span = setSec >= riseSec ? (setSec - riseSec) : (JulianDay - riseSec + setSec);
        return {span / Hour, riseSec / Hour, setSec / Hour};
    }
    // Single crossing near polar circle transition: integrate at 1-minute resolution.
    int litMin = 0;
    for (int m = 0; m < 1440; ++m) litMin += heightAtUtSec((m + 0.5) * Minute) >= HorizonDeg ? 1 : 0;
    return {litMin / 60.0, riseSec / Hour, setSec / Hour};
}

// Reference day lengths at June & December solstices across latitudes (USNO / NOAA, flat horizon + refraction):
//   North Pole (+90°):  24h 00m /  0h 00m
//   60° N:              18h 52m /  5h 52m
//   50° N (Czechia):    16h 22m /  8h 04m
//   Equator (0°):       12h 07m / 12h 07m
//   50° S:               8h 04m / 16h 22m
//   South Pole (−90°):   0h 00m / 24h 00m
void testDayLengthsAcrossLatitudes() {
    constexpr double JuneSolsticeUt = 2460482.5;   // 2024-06-21 00:00 UT
    constexpr double DecSolsticeUt = 2460665.5;    // 2024-12-21 00:00 UT
    constexpr double MarchEquinoxUt = 2460389.5;   // 2024-03-20 00:00 UT
    constexpr double SeptEquinoxUt = 2460575.5;    // 2024-09-22 00:00 UT

    struct Ref {
        double latitude;
        double juneHours;
        double decHours;
        double tolMin;
    };
    constexpr Ref Table[] = {
        { 90.0, 24.0,          0.0,           0.1},
        { 60.0, 18.0 + 52/60., 5.0 + 52/60.,  4.0},
        { 50.0, 16.0 + 22/60., 8.0 +  4/60.,  3.0},
        {  0.0, 12.0 +  7/60., 12.0 + 7/60.,  2.0},
        {-50.0,  8.0 +  4/60., 16.0 + 22/60., 3.0},
        {-90.0,  0.0,          24.0,          0.1},
    };

    for (const Ref& row : Table) {
        const DaySpan june = measureDay(JuneSolsticeUt, row.latitude);
        const DaySpan dec = measureDay(DecSolsticeUt, row.latitude);
        expect(std::abs(june.daylight - row.juneHours) * 60.0 < row.tolMin,
               "June solstice day length off USNO/NOAA reference (min)", (june.daylight - row.juneHours) * 60.0);
        expect(std::abs(dec.daylight - row.decHours) * 60.0 < row.tolMin,
               "December solstice day length off USNO/NOAA reference (min)", (dec.daylight - row.decHours) * 60.0);
    }

    // Equinoxes give 12h + (2 * 0.8333° / (15°/h * cos φ)) from refraction + solar semidiameter:
    // ~12h 07m at Equator, ~12h 10m at 50°, ~12h 13–15m at 60° (plus ≤2 min from declination shift across the UT day).
    for (double lat : {60.0, 50.0, 0.0, -50.0}) {
        const double expected = 12.0 + (2.0 * (-HorizonDeg)) / (15.0 * std::cos(lat * Degree));
        const double mar = measureDay(MarchEquinoxUt, lat).daylight;
        const double sep = measureDay(SeptEquinoxUt, lat).daylight;
        expect(std::abs(mar - expected) * 60.0 < 4.0, "March equinox day length off refraction model (min)", (mar - expected) * 60.0);
        expect(std::abs(sep - expected) * 60.0 < 4.0, "September equinox day length off refraction model (min)", (sep - expected) * 60.0);
    }
}

// USNO "Sunrise and Sunset Times Near the Solstices": because the equation of time falls rapidly (~−30 s/day)
// through December, at 50° N earliest sunset happens ~7–10 days BEFORE the Dec 21 solstice and latest sunrise
// happens ~9–12 days AFTER it, even though total daylight is shortest right on Dec 21.
void testSolsticeSunriseSunsetShift() {
    constexpr double Dec1Ut = 2460645.5;   // 2024-12-01 00:00 UT (day 0 = Dec 1, day 20 = Dec 21)
    double minDaylight = 1e9, minSunset = 1e9, maxSunrise = -1e9;
    int shortestDay = -1, earliestSunsetDay = -1, latestSunriseDay = -1;

    for (int d = 0; d <= 45; ++d) {
        const DaySpan span = measureDay(Dec1Ut + d, 50.0);
        if (span.daylight < minDaylight) minDaylight = span.daylight, shortestDay = d;
        if (span.sunset < minSunset) minSunset = span.sunset, earliestSunsetDay = d;
        if (span.sunrise > maxSunrise) maxSunrise = span.sunrise, latestSunriseDay = d;
    }

    expect(std::abs(shortestDay - 20) <= 1, "shortest day at 50° N is not Dec 21 (days after Dec 1)", shortestDay);
    expect(earliestSunsetDay >= 9 && earliestSunsetDay <= 14,
           "earliest sunset at 50° N is not 7–11 days before Dec 21 (days after Dec 1)", earliestSunsetDay);
    expect(latestSunriseDay >= 28 && latestSunriseDay <= 33,
           "latest sunrise at 50° N is not 8–13 days after Dec 21 (days after Dec 1)", latestSunriseDay);
    expect(earliestSunsetDay < shortestDay && shortestDay < latestSunriseDay,
           "sunrise/sunset extremes do not straddle the winter solstice");
}

// Equation of time all four yearly extrema (Feb −14.2m, May +3.7m, Jul −6.5m, Nov +16.4m) and the figure-8
// Analemma photographed every day at 12:00:00 mean solar time (UTC) from 50° N, 0° E.
void testAnalemma() {
    constexpr double Jan1NoonUt = 2460310.5 + 0.5;   // 2024-01-01 12:00:00 UT
    const geometry::Vec3 up = upAt(50.0, 0.0);
    const geometry::Vec3 east = {0.0, 1.0, 0.0};
    const geometry::Vec3 south = {std::sin(50.0 * Degree), 0.0, -std::cos(50.0 * Degree)};

    double minAlt = 1e9, maxAlt = -1e9;
    double upperEastMax = -1e9, upperWestMin = 1e9;
    double lowerEastMax = -1e9, lowerWestMin = 1e9;
    double maxEotMay = -1e9, minEotJul = 1e9;
    int zeroCrossings = 0;
    double prevAz = 0.0;
    double maxStepDeg = 0.0;
    geometry::Vec3 prevDir{}, firstDir{};

    for (int d = 0; d < 366; ++d) {
        const Sky sky = skyOn(Jan1NoonUt + d, DeltaT);
        const geometry::Vec3 s = sunDirection(sky);
        const double alt = std::asin(std::clamp(dot(s, up), -1.0, 1.0)) / Degree;
        // Signed azimuth offset from due South: positive when Sun is East of meridian (apparent noon later than 12:00,
        // i.e. EoT < 0), negative when Sun is West of meridian (EoT > 0).
        const double azFromSouth = std::atan2(dot(s, east), dot(s, south)) / Degree;
        const double eotMin = equationOfTime(sky) / Minute;

        minAlt = std::min(minAlt, alt);
        maxAlt = std::max(maxAlt, alt);
        if (d >= 110 && d <= 160) maxEotMay = std::max(maxEotMay, eotMin);
        if (d >= 185 && d <= 230) minEotJul = std::min(minEotJul, eotMin);

        if (sunDeclination(sky) > 0.0) {
            upperEastMax = std::max(upperEastMax, azFromSouth);
            upperWestMin = std::min(upperWestMin, azFromSouth);
        } else {
            lowerEastMax = std::max(lowerEastMax, azFromSouth);
            lowerWestMin = std::min(lowerWestMin, azFromSouth);
        }

        if (d == 0) {
            firstDir = s;
        } else {
            if ((prevAz <= 0.0 && azFromSouth > 0.0) || (prevAz >= 0.0 && azFromSouth < 0.0)) ++zeroCrossings;
            maxStepDeg = std::max(maxStepDeg, degreesBetween(prevDir, s));
        }
        prevAz = azFromSouth;
        prevDir = s;
    }

    // Secondary EoT extrema (Feb & Nov are already checked in testSolarTime).
    expect(std::abs(maxEotMay - 3.7) < 0.25, "May equation-of-time maximum off (min)", maxEotMay);
    expect(std::abs(minEotJul + 6.5) < 0.25, "July equation-of-time minimum off (min)", minEotJul);

    // Analemma vertical span at 50° N: 16.56° (Dec 21) .. 63.44° (Jun 21).
    expect(std::abs(minAlt - (40.0 - Obliquity)) < 0.2, "Analemma winter altitude off (deg)", minAlt);
    expect(std::abs(maxAlt - (40.0 + Obliquity)) < 0.2, "Analemma summer altitude off (deg)", maxAlt);

    // Asymmetric figure-8: four meridian crossings a year, and the winter (lower) loop is much wider than the
    // summer (upper) loop in azimuth.
    expect(zeroCrossings == 4, "Analemma does not cross the meridian four times a year", zeroCrossings);
    const double upperWidth = upperEastMax - upperWestMin;
    const double lowerWidth = lowerEastMax - lowerWestMin;
    expect(upperWidth > 4.0 && upperWidth < 7.0, "Analemma upper loop azimuth width off (deg)", upperWidth);
    expect(lowerWidth > 7.0 && lowerWidth < 10.0, "Analemma lower loop azimuth width off (deg)", lowerWidth);
    expect(lowerWidth > upperWidth * 1.3, "Analemma winter loop is not wider than summer loop", lowerWidth / upperWidth);

    // Smooth daily progression and closed curve at 12:00 UT: 365 days later differs by 0.2422 d of orbital motion
    // (< 0.2°), and 1461 days later (3 common + 1 leap year) returns to within 0.03°!
    expect(maxStepDeg < 0.5, "Analemma has a discontinuous daily jump (deg)", maxStepDeg);
    const geometry::Vec3 afterOneYear = sunDirection(skyOn(Jan1NoonUt + 365, DeltaT));
    const geometry::Vec3 afterFourYears = sunDirection(skyOn(Jan1NoonUt + 1461, DeltaT));
    expect(degreesBetween(firstDir, afterOneYear) < 0.25, "Analemma does not close after 365 days (deg)", degreesBetween(firstDir, afterOneYear));
    expect(degreesBetween(firstDir, afterFourYears) < 0.05, "Analemma does not close after a 4-year leap cycle (deg)", degreesBetween(firstDir, afterFourYears));
}

} // namespace

void testAstronomySeasons() {
    testDayLengthsAcrossLatitudes();
    testSolsticeSunriseSunsetShift();
    testAnalemma();
}
