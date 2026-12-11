#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "solar-eclipse/fn/ComputeSolarDiscOccultation.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"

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
    const auto configuration = makePostImpactOrbitConfiguration();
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

} // namespace

int runEclipseAstronomyTests() {
    const bool solar = verifySolarGeometry() && verifyEclipseAtHorizon();
    const bool lunar = verifyLunarGeometry();
    const bool simulated = verifyEventsFromSimulationClock();
    int failureCount = 0;
    requireSimulationCondition(failureCount, solar, "Solar eclipse geometry and visibility at the horizon");
    requireSimulationCondition(failureCount, lunar, "Lunar eclipse geometry and obscuration");
    requireSimulationCondition(failureCount, simulated, "Solar and lunar eclipses within two years of generation");
    return failureCount;
}

} // namespace derivean::simulation::test
