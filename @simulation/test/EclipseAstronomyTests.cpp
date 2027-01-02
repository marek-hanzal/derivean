// Cohesive CPU eclipse-astronomy verification suite (366 lines): tests solar/lunar occultation geometry, horizon
// clipping, deep-time eclipse occurrence, and deterministic local solar/lunar eclipse search boundary cases.
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/FindNextSyzygy.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-eclipse/fn/FindNextLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ComputeSolarDiscOccultation.hpp"
#include "solar-eclipse/fn/FindNextLocalSolarEclipse.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

namespace {

using namespace astronomy;
using namespace math;

constexpr double planetRadiusMeters = 6'371'000.0;

bool verifySolarGeometry() {
    PlanetSkyAstronomyState sky{};
    const Vector3Double observer{planetRadiusMeters, 0.0, 0.0};
    sky.moon.earthCenteredPositionMeters = {370'000'000.0, 0.0, 0.0};
    const auto total = observeSolarEclipse(sky, observer, planetRadiusMeters);
    const auto midnight = observeSolarEclipse(sky, scaleVector(observer, -1.0), planetRadiusMeters);
    const auto offTrack = observeSolarEclipse(
        sky, {planetRadiusMeters * std::sqrt(0.5), planetRadiusMeters * std::sqrt(0.5), 0.0}, planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters = {406'000'000.0, 0.0, 0.0};
    const auto annular = observeSolarEclipse(sky, observer, planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters.coordinateY = 2'500'000.0;
    const auto partial = observeSolarEclipse(sky, observer, planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters.coordinateY = 4'500'000.0;
    const auto miss = observeSolarEclipse(sky, observer, planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters = {-406'000'000.0, 0.0, 0.0};
    const auto opposition = observeSolarEclipse(sky, observer, planetRadiusMeters);

    // Two unit disks one radius apart overlap by 2*pi/3 - sqrt(3)/2 square units.
    const double solarRadius = std::asin(nominalSolarRadiusMeters / astronomicalUnitMeters);
    const double equalDiskDistanceMeters = lunarMeanRadiusMeters / std::sin(solarRadius);
    const auto equalDisks = computeSolarDiscOccultation(
        {astronomicalUnitMeters, 0.0, 0.0},
        {equalDiskDistanceMeters * std::cos(solarRadius), equalDiskDistanceMeters * std::sin(solarRadius), 0.0},
        lunarMeanRadiusMeters);
    const double expectedAreaFraction = 2.0 / 3.0 - std::sqrt(3.0) / (2.0 * std::numbers::pi);
    return total.kind == SolarDiscOccultationKind::Total && total.obscuredSolarDiscFraction == 1.0 &&
           midnight.kind == SolarDiscOccultationKind::None && offTrack.kind == SolarDiscOccultationKind::None &&
           annular.kind == SolarDiscOccultationKind::Annular && annular.obscuredSolarDiscFraction > 0.85 &&
           annular.obscuredSolarDiscFraction < 1.0 && partial.kind == SolarDiscOccultationKind::Partial &&
           partial.obscuredSolarDiscFraction > 0.0 && partial.obscuredSolarDiscFraction < 0.5 &&
           miss.kind == SolarDiscOccultationKind::None && opposition.kind == SolarDiscOccultationKind::None &&
           equalDisks.kind == SolarDiscOccultationKind::Partial &&
           std::abs(equalDisks.obscuredSolarDiscFraction - expectedAreaFraction) < 1.0e-12;
}

bool verifyEclipseAtHorizon() {
    PlanetSkyAstronomyState sky{};
    const Vector3Double observer{planetRadiusMeters, 0.0, 0.0};
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const auto bodyPosition = [&](double altitudeDegrees, double azimuthDegrees, double distanceMeters) {
        const double altitude = altitudeDegrees * radiansPerDegree;
        const double azimuth = azimuthDegrees * radiansPerDegree;
        const Vector3Double direction{std::sin(altitude), std::cos(altitude) * std::sin(azimuth),
                                      std::cos(altitude) * std::cos(azimuth)};
        return addVectors(observer, scaleVector(direction, distanceMeters));
    };
    sky.earthCenteredSunPositionMeters = bodyPosition(0.0, 0.0, astronomicalUnitMeters);
    sky.moon.earthCenteredPositionMeters = bodyPosition(-0.3, 0.0, 395'000'000.0);
    const bool lunarLimbHidden =
        observeSolarEclipse(sky, observer, planetRadiusMeters).kind == SolarDiscOccultationKind::None;
    // At -0.2 degrees both bodies clear the horizon, but their overlap lies below it.
    sky.earthCenteredSunPositionMeters = bodyPosition(-0.2, 0.0, astronomicalUnitMeters);
    sky.moon.earthCenteredPositionMeters = bodyPosition(-0.2, 0.4, 395'000'000.0);
    const auto hiddenOverlap = observeSolarEclipse(sky, observer, planetRadiusMeters);
    const auto geometricOverlap = computeSolarDiscOccultation(
        subtractVectors(sky.earthCenteredSunPositionMeters, observer),
        subtractVectors(sky.moon.earthCenteredPositionMeters, observer), lunarMeanRadiusMeters);
    sky.earthCenteredSunPositionMeters = bodyPosition(-0.1, 0.0, astronomicalUnitMeters);
    sky.moon.earthCenteredPositionMeters = bodyPosition(-0.1, 0.4, 395'000'000.0);
    const auto visibleOverlap = observeSolarEclipse(sky, observer, planetRadiusMeters);
    return lunarLimbHidden && hiddenOverlap.kind == SolarDiscOccultationKind::None &&
           geometricOverlap.kind == SolarDiscOccultationKind::Partial &&
           visibleOverlap.kind == SolarDiscOccultationKind::Partial;
}

bool verifyLunarGeometry() {
    PlanetSkyAstronomyState sky{};
    sky.moon.earthCenteredPositionMeters = {-384'400'000.0, 0.0, 0.0};
    const bool total = evaluateLunarEclipse(sky, planetRadiusMeters) == LunarEclipseKind::Total;
    sky.moon.earthCenteredPositionMeters.coordinateY = 5'000'000.0;
    const bool partial = evaluateLunarEclipse(sky, planetRadiusMeters) == LunarEclipseKind::Partial;
    const double surfaceOffsetMeters = lunarMeanRadiusMeters * std::sqrt(0.5);
    const auto& moon = sky.moon.earthCenteredPositionMeters;
    const double nearSideFraction = computeLunarDirectSunlightFraction(
        sky, addVectors(moon, {surfaceOffsetMeters, -surfaceOffsetMeters, 0.0}), planetRadiusMeters);
    const double farSideFraction = computeLunarDirectSunlightFraction(
        sky, addVectors(moon, {surfaceOffsetMeters, surfaceOffsetMeters, 0.0}), planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters.coordinateY = 7'000'000.0;
    const bool penumbral = evaluateLunarEclipse(sky, planetRadiusMeters) == LunarEclipseKind::Penumbral;
    sky.moon.earthCenteredPositionMeters.coordinateY = 11'000'000.0;
    const bool miss = evaluateLunarEclipse(sky, planetRadiusMeters) == LunarEclipseKind::None;
    const double unobscured = computeLunarDirectSunlightFraction(
        sky, addVectors(moon, {lunarMeanRadiusMeters, 0.0, 0.0}), planetRadiusMeters);
    sky.moon.earthCenteredPositionMeters = {384'400'000.0, 0.0, 0.0};
    const bool conjunction = evaluateLunarEclipse(sky, planetRadiusMeters) == LunarEclipseKind::None;
    return total && partial && penumbral && miss && conjunction && nearSideFraction == 0.0 && farSideFraction > 0.0 &&
           farSideFraction < 1.0 && unobscured == 1.0;
}

bool verifyEventsFromSimulationClock() {
    const auto configuration = makeInitialOrbitConfiguration();
    constexpr double generationEndSeconds = 4.568e9 * chronology::secondsPerJulianYear;
    constexpr int hoursPerSearch = 2 * 366 * 24;
    constexpr double secondsPerHour = chronology::secondsPerJulianDay / 24.0;
    int solarHour = -1;
    int lunarHour = -1;
    for (int hour = 0; hour < hoursPerSearch && (solarHour < 0 || lunarHour < 0); ++hour) {
        const auto sky = evaluatePlanetSkyAstronomy(configuration, {generationEndSeconds, hour * secondsPerHour});
        if (lunarHour < 0 && evaluateLunarEclipse(sky, planetRadiusMeters) != LunarEclipseKind::None) {
            lunarHour = hour;
        }
        if (solarHour >= 0) {
            continue;
        }
        const auto& moonCenter = sky.moon.earthCenteredPositionMeters;
        const auto shadowDirectionUnit =
            normalizeVector(subtractVectors(moonCenter, sky.earthCenteredSunPositionMeters));
        if (computeDotProduct(moonCenter, shadowDirectionUnit) >= 0.0) {
            continue;
        }
        const auto closestAxisPoint = projectOntoTangentPlane(moonCenter, shadowDirectionUnit);
        const double distanceSquaredMeters = computeVectorLengthSquared(closestAxisPoint);
        if (distanceSquaredMeters >= planetRadiusMeters * planetRadiusMeters) {
            continue;
        }
        const double entryDistanceMeters = std::sqrt(planetRadiusMeters * planetRadiusMeters - distanceSquaredMeters);
        const auto observer = subtractVectors(closestAxisPoint, scaleVector(shadowDirectionUnit, entryDistanceMeters));
        const auto solar = observeSolarEclipse(sky, observer, planetRadiusMeters);
        if ((solar.kind == SolarDiscOccultationKind::Total || solar.kind == SolarDiscOccultationKind::Annular) &&
            observeSolarEclipse(sky, scaleVector(observer, -1.0), planetRadiusMeters).kind ==
                SolarDiscOccultationKind::None) {
            solarHour = hour;
        }
    }
    if (currentTest.verbose || solarHour < 0 || lunarHour < 0) {
        std::printf("[eclipse-astronomy] Solar hour %d, lunar hour %d relative to the generation boundary.\n",
                    solarHour, lunarHour);
    }
    return solarHour >= 0 && lunarHour >= 0;
}

bool verifyNextLocalEclipseSearch() {
    const auto configuration = makeInitialOrbitConfiguration();
    const time::SimulationClock startClock{4.568e9 * chronology::secondsPerJulianYear, 0.0};
    const Vector3Double equatorialSite{1.0, 0.0, 0.0};
    const Vector3Double observerPosition = scaleVector(equatorialSite, planetRadiusMeters);

    const LocalSolarEclipseEvent localSolar = findNextLocalSolarEclipse(
        configuration, startClock, equatorialSite, planetRadiusMeters, 10.0 * chronology::secondsPerJulianYear, false);
    if (!localSolar.found || localSolar.kind == SolarDiscOccultationKind::None ||
        !(localSolar.maximumObscuredSolarDiscFraction > 0.0)) {
        return false;
    }
    const auto solarSky = evaluatePlanetSkyAstronomy(configuration, localSolar.maximumClock);
    const auto verifiedSolar = observeSolarEclipse(solarSky, observerPosition, planetRadiusMeters);
    if (verifiedSolar.kind != localSolar.kind ||
        std::abs(verifiedSolar.obscuredSolarDiscFraction - localSolar.maximumObscuredSolarDiscFraction) > 1.0e-9) {
        return false;
    }

    // 1. Short 1-hour asymmetric window AND 0.80-day boundary-zone window enclosing a known solar eclipse must find it.
    const time::SimulationClock shortSolarStart = time::advanceSimulationClock(localSolar.maximumClock, -2'700.0);
    const LocalSolarEclipseEvent shortWindowSolar =
        findNextLocalSolarEclipse(configuration, shortSolarStart, equatorialSite, planetRadiusMeters, 3'600.0, false);
    const time::SimulationClock boundarySolarStart =
        time::advanceSimulationClock(localSolar.maximumClock, -0.80 * chronology::secondsPerJulianDay);
    const LocalSolarEclipseEvent boundaryWindowSolar =
        findNextLocalSolarEclipse(configuration, boundarySolarStart, equatorialSite, planetRadiusMeters,
                                  90.0 * chronology::secondsPerJulianDay, false);
    const bool shortSolarPassed =
        shortWindowSolar.found && std::abs(shortWindowSolar.elapsedToMaximumSeconds - 2'700.0) < 5.0 &&
        boundaryWindowSolar.found &&
        std::abs(boundaryWindowSolar.elapsedToMaximumSeconds - 0.80 * chronology::secondsPerJulianDay) < 5.0;

    // 2. Central solar eclipses (requireCentralEclipse = true): verify both a total and an off-noon annular eclipse
    // place maximumClock cleanly centered between secondContactClock and thirdContactClock (never pushed to C2/C3!).
    bool centralTotalPassed = false;
    bool centralAnnularPassed = false;
    {
        constexpr double secondsPerHour = chronology::secondsPerJulianDay / 24.0;
        for (int hour = 0; hour < 6 * 366 * 24 && (!centralTotalPassed || !centralAnnularPassed); ++hour) {
            const auto sampleClock = time::advanceSimulationClock(startClock, hour * secondsPerHour);
            const auto sampleSky = evaluatePlanetSkyAstronomy(configuration, sampleClock);
            const auto& moonCenter = sampleSky.moon.earthCenteredPositionMeters;
            const auto shadowAxis =
                normalizeVector(subtractVectors(moonCenter, sampleSky.earthCenteredSunPositionMeters));
            if (computeDotProduct(moonCenter, shadowAxis) >= 0.0) {
                continue;
            }
            const auto closestAxisPoint = projectOntoTangentPlane(moonCenter, shadowAxis);
            const double distanceSquared = computeVectorLengthSquared(closestAxisPoint);
            if (distanceSquared >= planetRadiusMeters * planetRadiusMeters) {
                continue;
            }
            const double entryDistance = std::sqrt(planetRadiusMeters * planetRadiusMeters - distanceSquared);
            const auto centralSite =
                normalizeVector(subtractVectors(closestAxisPoint, scaleVector(shadowAxis, entryDistance)));
            const auto centralObserver = scaleVector(centralSite, planetRadiusMeters);
            const auto sampleObservation = observeSolarEclipse(sampleSky, centralObserver, planetRadiusMeters);
            const bool wantTotal = !centralTotalPassed && sampleObservation.kind == SolarDiscOccultationKind::Total;
            const bool wantAnnular =
                !centralAnnularPassed && sampleObservation.kind == SolarDiscOccultationKind::Annular;
            if (!wantTotal && !wantAnnular) {
                continue;
            }
            const time::SimulationClock centralWindowStart =
                time::advanceSimulationClock(sampleClock, -5.0 * secondsPerHour);
            const LocalSolarEclipseEvent centralEvent = findNextLocalSolarEclipse(
                configuration, centralWindowStart, centralSite, planetRadiusMeters, 12.0 * secondsPerHour, true);
            if (!centralEvent.found || centralEvent.kind != sampleObservation.kind) {
                continue;
            }
            const double halfBeforeSeconds = time::computeSimulationClockDifferenceSeconds(
                centralEvent.maximumClock, centralEvent.secondContactClock);
            const double halfAfterSeconds = time::computeSimulationClockDifferenceSeconds(
                centralEvent.thirdContactClock, centralEvent.maximumClock);
            const auto isCentralAtClock = [&](const time::SimulationClock& clock) {
                return observeSolarEclipse(evaluatePlanetSkyAstronomy(configuration, clock), centralObserver,
                                           planetRadiusMeters)
                           .kind == sampleObservation.kind;
            };
            const bool secondContactBracketValid =
                !isCentralAtClock(time::advanceSimulationClock(centralEvent.secondContactClock, -0.5)) &&
                isCentralAtClock(time::advanceSimulationClock(centralEvent.secondContactClock, +0.5));
            const bool thirdContactBracketValid =
                isCentralAtClock(time::advanceSimulationClock(centralEvent.thirdContactClock, -0.5)) &&
                !isCentralAtClock(time::advanceSimulationClock(centralEvent.thirdContactClock, +0.5));
            const bool centered = (halfBeforeSeconds > 5.0) && (halfAfterSeconds > 5.0) &&
                                  (std::abs(halfBeforeSeconds - halfAfterSeconds) < 3.0) && secondContactBracketValid &&
                                  thirdContactBracketValid;
            if (wantTotal) {
                centralTotalPassed = centered;
            }
            if (wantAnnular) {
                centralAnnularPassed = centered;
            }
        }
    }

    // 3. Total lunar eclipse + short 1-hour & 0.80-day windows + moonrise visibility when peak is below horizon.
    const LocalLunarEclipseEvent localBloodMoon = findNextLocalLunarEclipse(
        configuration, startClock, equatorialSite, planetRadiusMeters, 10.0 * chronology::secondsPerJulianYear, true);
    if (!localBloodMoon.found || !localBloodMoon.hasUmbralContacts || localBloodMoon.kind != LunarEclipseKind::Total ||
        !(localBloodMoon.lunarElevationRadiansAtMaximum > 0.0)) {
        return false;
    }
    const auto lunarSky = evaluatePlanetSkyAstronomy(configuration, localBloodMoon.maximumClock);
    const auto verifiedLunarKind = evaluateLunarEclipse(lunarSky, planetRadiusMeters);
    const auto verifiedMoonObservation = observeMoon(lunarSky, observerPosition);
    const double verifiedElevationSine = computeDotProduct(equatorialSite, verifiedMoonObservation.directionUnit);
    const auto beforeUmbraSky =
        evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(localBloodMoon.umbralStartClock, -60.0));
    const auto afterUmbraSky =
        evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(localBloodMoon.umbralEndClock, 60.0));
    const bool boundariesValid = evaluateLunarEclipse(beforeUmbraSky, planetRadiusMeters) != LunarEclipseKind::Total &&
                                 evaluateLunarEclipse(afterUmbraSky, planetRadiusMeters) != LunarEclipseKind::Total;

    const time::SimulationClock shortLunarStart = time::advanceSimulationClock(localBloodMoon.maximumClock, -2'400.0);
    const LocalLunarEclipseEvent shortWindowLunar =
        findNextLocalLunarEclipse(configuration, shortLunarStart, equatorialSite, planetRadiusMeters, 3'600.0, true);
    const time::SimulationClock boundaryLunarStart =
        time::advanceSimulationClock(localBloodMoon.maximumClock, -0.80 * chronology::secondsPerJulianDay);
    const LocalLunarEclipseEvent boundaryWindowLunar =
        findNextLocalLunarEclipse(configuration, boundaryLunarStart, equatorialSite, planetRadiusMeters,
                                  90.0 * chronology::secondsPerJulianDay, true);
    const time::SimulationClock stalePostLunarStart =
        time::advanceSimulationClock(localBloodMoon.maximumClock, 6.0 * 3'600.0);
    const bool stalePastSyzygyRejected =
        !findNextGeocentricSyzygy(configuration, stalePostLunarStart, 0.0, 3'600.0, -1.0).found;
    const bool shortLunarPassed =
        shortWindowLunar.found && std::abs(shortWindowLunar.elapsedToMaximumSeconds - 2'400.0) < 5.0 &&
        boundaryWindowLunar.found &&
        std::abs(boundaryWindowLunar.elapsedToMaximumSeconds - 0.80 * chronology::secondsPerJulianDay) < 5.0 &&
        stalePastSyzygyRejected;

    // Choose a site just behind the geometric lunar horizon at totality peak (-2 deg elevation) that rotates into
    // view before totality ends: moonrise visibility must find the eclipse despite negative peak elevation.
    const auto peakMoonDirection = normalizeVector(lunarSky.moon.earthCenteredPositionMeters);
    const auto endMoonDirection = normalizeVector(
        evaluatePlanetSkyAstronomy(configuration, localBloodMoon.umbralEndClock).moon.earthCenteredPositionMeters);
    const auto eastRotationAxis = normalizeVector(subtractVectors(
        endMoonDirection, scaleVector(peakMoonDirection, computeDotProduct(endMoonDirection, peakMoonDirection))));
    const auto moonriseSite = normalizeVector(addVectors(
        scaleVector(peakMoonDirection, -0.035), scaleVector(eastRotationAxis, std::sqrt(1.0 - 0.035 * 0.035))));
    const LocalLunarEclipseEvent moonriseLunar =
        findNextLocalLunarEclipse(configuration, shortLunarStart, moonriseSite, planetRadiusMeters, 3'600.0, true);
    const bool moonrisePassed = moonriseLunar.found && moonriseLunar.lunarElevationRadiansAtMaximum < 0.0 &&
                                moonriseLunar.maximumVisibleLunarElevationRadians > 0.0;

    // 4. Penumbral-only lunar eclipse semantics: must locate an actual penumbral-only eclipse and confirm
    // hasUmbralContacts == false with zero invalid bisection.
    bool penumbralSemanticsChecked = false;
    time::SimulationClock penumbralCursor = startClock;
    for (int searchIndex = 0; searchIndex < 32; ++searchIndex) {
        const LocalLunarEclipseEvent candidate =
            findNextLocalLunarEclipse(configuration, penumbralCursor, equatorialSite, planetRadiusMeters,
                                      2.0 * chronology::secondsPerJulianYear, false);
        if (!candidate.found) {
            break;
        }
        if (candidate.kind == LunarEclipseKind::Penumbral) {
            penumbralSemanticsChecked =
                !candidate.hasUmbralContacts &&
                time::areSimulationClocksEqual(candidate.umbralStartClock, candidate.maximumClock) &&
                time::areSimulationClocksEqual(candidate.umbralEndClock, candidate.maximumClock);
            break;
        }
        penumbralCursor = time::advanceSimulationClock(candidate.maximumClock, 20.0 * chronology::secondsPerJulianDay);
    }

    if (currentTest.verbose) {
        std::printf("[eclipse-astronomy] Next local solar eclipse at +%.2f d (obscuration=%.4f, elev=%.2f deg), "
                    "total=%d annular=%d shortSolar=%d | next total lunar at +%.2f d (elev=%.2f deg), shortLunar=%d "
                    "moonrise=%d penumbralOk=%d.\n",
                    localSolar.elapsedToMaximumSeconds / chronology::secondsPerJulianDay,
                    localSolar.maximumObscuredSolarDiscFraction,
                    localSolar.solarElevationRadiansAtMaximum * (180.0 / std::numbers::pi), centralTotalPassed ? 1 : 0,
                    centralAnnularPassed ? 1 : 0, shortSolarPassed ? 1 : 0,
                    localBloodMoon.elapsedToMaximumSeconds / chronology::secondsPerJulianDay,
                    localBloodMoon.lunarElevationRadiansAtMaximum * (180.0 / std::numbers::pi),
                    shortLunarPassed ? 1 : 0, moonrisePassed ? 1 : 0, penumbralSemanticsChecked ? 1 : 0);
    }
    return shortSolarPassed && centralTotalPassed && centralAnnularPassed &&
           verifiedLunarKind == LunarEclipseKind::Total && verifiedElevationSine > 0.0 && boundariesValid &&
           shortLunarPassed && moonrisePassed && penumbralSemanticsChecked;
}

} // namespace

int runEclipseAstronomyTests() {
    const bool solar = verifySolarGeometry() && verifyEclipseAtHorizon();
    const bool lunar = verifyLunarGeometry();
    const bool simulated = verifyEventsFromSimulationClock();
    const bool localSearch = verifyNextLocalEclipseSearch();
    int failureCount = 0;
    requireSimulationCondition(failureCount, solar, "Solar eclipse geometry and visibility at the horizon");
    requireSimulationCondition(failureCount, lunar, "Lunar eclipse geometry and obscuration");
    requireSimulationCondition(failureCount, simulated, "Solar and lunar eclipses within two years of generation");
    requireSimulationCondition(failureCount, localSearch, "Local solar and total lunar eclipse search accuracy");
    return failureCount;
}

} // namespace derivean::simulation::test
