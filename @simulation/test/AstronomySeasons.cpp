// Seasonal day lengths across latitudes, USNO solstice sunrise/sunset shift from the equation of time,
// and the yearly figure-8 Analemma at mean solar noon (USNO / NOAA solar calculation benchmarks).
#include "AstronomyFixture.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Orbit.hpp"
#include "astronomy/fn/Place.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;
using namespace derivean::astronomy;
using namespace derivean::astronomytest;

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

// Milankovitch orbital forcing (Berger 1978; Laskar et al. 2004):
// verifies 41 kyr obliquity, 100/405 kyr eccentricity, and 19/23 kyr precession spectral peaks,
// coarse-step anti-aliasing via milankovitchAveraged, and glacial-interglacial climate/ice swings.
void testMilankovitchSpectralAndGlacialSwings() {
    constexpr int N = 1200; // 1.2 Myr sampled every 1 kyr
    constexpr double DtKyr = 1.0;
    std::vector<double> ecc(N), obl(N), insol(N), force(N);
    double minEcc = 1e9, maxEcc = -1e9, minOblDeg = 1e9, maxOblDeg = -1e9, minInsol = 1e9, maxInsol = -1e9;
    for (int i = 0; i < N; ++i) {
        const MilankovitchState m = milankovitchAt(42, double(i) * DtKyr * 1000.0);
        ecc[i] = m.eccentricity;
        obl[i] = m.obliquityRad;
        insol[i] = m.insolation65NAnomalyWm2;
        force[i] = m.orbitalForcingFactor;
        minEcc = std::min(minEcc, m.eccentricity);
        maxEcc = std::max(maxEcc, m.eccentricity);
        minOblDeg = std::min(minOblDeg, m.obliquityRad / Degree);
        maxOblDeg = std::max(maxOblDeg, m.obliquityRad / Degree);
        minInsol = std::min(minInsol, m.insolation65NAnomalyWm2);
        maxInsol = std::max(maxInsol, m.insolation65NAnomalyWm2);
    }
    expect(minEcc >= 0.0 && maxEcc > 0.04 && maxEcc < 0.075, "Milankovitch eccentricity envelope out of range", maxEcc);
    expect(minOblDeg > 21.5 && minOblDeg < 22.8 && maxOblDeg > 23.9 && maxOblDeg < 25.0,
           "Milankovitch obliquity envelope out of range (deg)", maxOblDeg - minOblDeg);
    expect(maxInsol - minInsol > 50.0, "65°N summer insolation swing too small (W/m^2)", maxInsol - minInsol);

    // Zero-mean DFT power at period P (kyr).
    const auto dftPower = [](const std::vector<double>& x, double periodKyr) {
        double mean = 0.0;
        for (double v : x) mean += v;
        mean /= double(x.size());
        double re = 0.0, im = 0.0;
        const double omega = 2.0 * std::numbers::pi / periodKyr;
        for (size_t i = 0; i < x.size(); ++i) {
            const double dx = x[i] - mean;
            re += dx * std::cos(omega * double(i));
            im += dx * std::sin(omega * double(i));
        }
        return (re * re + im * im) / (double(x.size()) * double(x.size()));
    };

    // Obliquity dominant spectral peak near 41 kyr.
    const double pObl41 = dftPower(obl, 41.0);
    const double pOblBg = dftPower(obl, 70.0);
    expect(pObl41 > pOblBg * 25.0, "obliquity lacks dominant 41 kyr spectral peak", pObl41 / std::max(1e-30, pOblBg));

    // Eccentricity dominant spectral peaks near ~100 kyr (95-125 kyr band) and ~405 kyr.
    const double pEcc100 = std::max({dftPower(ecc, 95.0), dftPower(ecc, 100.0), dftPower(ecc, 124.0)});
    const double pEcc405 = dftPower(ecc, 405.0);
    const double pEccBg = dftPower(ecc, 55.0);
    expect(pEcc100 > pEccBg * 15.0, "eccentricity lacks ~100 kyr spectral peak", pEcc100 / std::max(1e-30, pEccBg));
    expect(pEcc405 > pEccBg * 15.0, "eccentricity lacks ~405 kyr spectral peak", pEcc405 / std::max(1e-30, pEccBg));

    // 65°N insolation & orbital forcing carry strong 41 kyr, 19/23 kyr precession, and ~100 kyr peaks.
    const double pIns41 = dftPower(insol, 41.0);
    const double pIns23 = std::max(dftPower(insol, 22.4), dftPower(insol, 23.7));
    const double pIns19 = dftPower(insol, 19.0);
    const double pInsBg = dftPower(insol, 65.0);
    expect(pIns41 > pInsBg * 15.0, "65°N insolation lacks 41 kyr obliquity peak", pIns41 / std::max(1e-30, pInsBg));
    expect(pIns23 > pInsBg * 15.0 && pIns19 > pInsBg * 5.0, "65°N insolation lacks 19/23 kyr precession peaks", pIns23 / std::max(1e-30, pInsBg));
    const double pFor41 = dftPower(force, 41.0);
    const double pFor100 = std::max({dftPower(force, 95.0), dftPower(force, 100.0), dftPower(force, 124.0)});
    const double pForBg = dftPower(force, 65.0);
    expect(pFor41 > pForBg * 10.0 && pFor100 > pForBg * 5.0,
           "orbitalForcingFactor lacks combined 41 kyr & ~100 kyr glacial pacing peaks", pFor100 / std::max(1e-30, pForBg));

    // Coarse 1 Myr geological averaging stays smooth and alias-free near secular mean.
    double maxCoarseAnom = 0.0;
    for (int s = 0; s < 20; ++s) {
        const MilankovitchState avg = milankovitchAveraged(42, (double(s) + 0.5) * 1.0e6, 1.0e6);
        maxCoarseAnom = std::max(maxCoarseAnom, std::abs(avg.insolation65NAnomalyWm2));
        expect(avg.orbitalForcingFactor > 0.995 && avg.orbitalForcingFactor < 1.006,
               "1 Myr averaged orbitalForcingFactor drifted or aliased", avg.orbitalForcingFactor);
    }
    expect(maxCoarseAnom < 5.0, "1 Myr averaged 65°N insolation anomaly aliased (W/m^2)", maxCoarseAnom);

    // Glacial-interglacial climate & ice-sheet response over 120 kyr (5 kyr steps) on a cool Earth.
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t nCells = size_t(p.grid->cells);
    p.time = 4.35e9; // Pleistocene-like insolation where polar/high-lat ice sheets actively breathe
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = 1600.0;
    p.state.coreKelvin = 4110.0;
    p.state.co2Bar = 0.00022;
    p.state.oxygenBar = 0.21;
    p.state.lithosphereM = 95'000.0;
    p.lid.solidLid.assign(nCells, 95'000.0f);
    p.crust.magmaShare.assign(nCells, 0.0f);
    p.ocean.surfaceWater = 1.335e18;
    p.ocean.salinity = 35.0;
    p.ocean.seaLevel = 0.0;
    p.ocean.oceanWet.assign(nCells, 1);
    p.ocean.marinePoolLevel.clear();
    p.ocean.marineCellM3.clear();
    p.hydrology.freshwaterLevel.clear();
    p.hydrology.freshwaterCellM3.clear();
    p.hydrology.freshwaterVolume = 0.0;
    p.topography.elevation.assign(nCells, -3000.0f);
    p.crust.felsic.assign(nCells, 0.0);
    p.crust.basalt.assign(nCells, 0.0);
    p.crust.sediment.assign(nCells, 0.0);
    for (size_t i = 0; i < nCells; ++i) {
        const double a = p.grid->area[i];
        if (std::abs(p.grid->centre[i].z) > 0.72) {
            p.ocean.oceanWet[i] = 0;
            p.topography.elevation[i] = 1400.0f;
            p.crust.felsic[i] = 35'000.0 * a;
        } else {
            p.crust.basalt[i] = 7100.0 * a;
        }
    }
    p.climate.surfaceKelvin = 282.0;
    p.climate.temperature.clear();
    p.climate.precipitation.assign(nCells, 0.6f);
    p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.boundWater + p.ledger.dissolvedWater
                            + p.ledger.trappedWater + p.ledger.slabWater + p.ledger.magmaticWater
                            + p.ledger.iceSheetWater + p.ledger.escapedWater;
    // Spin up 50 kyr to reach radiative equilibrium before measuring Milankovitch swings.
    for (int s = 0; s < 10; ++s) {
        planet::stepPlanetaryState(p, 5000.0, nullptr);
        p.time += 5000.0;
    }
    double tMin = 1e9, tMax = -1e9, iceMin = 1e30, iceMax = -1.0;
    for (int s = 0; s < 24; ++s) {
        planet::stepPlanetaryState(p, 5000.0, nullptr);
        p.time += 5000.0;
        tMin = std::min(tMin, p.climate.surfaceKelvin);
        tMax = std::max(tMax, p.climate.surfaceKelvin);
        iceMin = std::min(iceMin, p.ledger.iceSheetWater);
        iceMax = std::max(iceMax, p.ledger.iceSheetWater);
    }
    expect(tMax - tMin > 0.8 && tMax - tMin < 20.0,
           "Milankovitch glacial-interglacial temperature swing out of physical range (K)", tMax - tMin);
    expect(iceMax > 0.0 && iceMax > iceMin,
           "continental ice sheets did not respond to Milankovitch orbital forcing");
}

} // namespace

void testAstronomySeasons() {
    testDayLengthsAcrossLatitudes();
    testSolsticeSunriseSunsetShift();
    testAnalemma();
    testMilankovitchSpectralAndGlacialSwings();
}
