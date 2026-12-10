#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-light/fn/EvaluateLunarSurfaceLight.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

namespace {

using namespace astronomy;
using namespace math;

constexpr double earthRadiusMeters = 6'371'000.0;
constexpr double modernDistanceMeters = 384'400'000.0;
constexpr double radiansPerDegree = std::numbers::pi / 180.0;
constexpr Vector3Double vertical{1.0, 0.0, 0.0};
constexpr Vector3Double surfacePositionMeters{earthRadiusMeters, 0.0, 0.0};

PlanetSkyAstronomyState arrangeMoon(double phaseDegrees, double distanceMeters = modernDistanceMeters,
                                    double altitudeDegrees = 90.0) {
    const double altitude = altitudeDegrees * radiansPerDegree;
    const double phase = phaseDegrees * radiansPerDegree;
    const Vector3Double direction{std::sin(altitude), std::cos(altitude), 0.0};
    PlanetSkyAstronomyState sky{};
    sky.planet.solarConstantWattsPerSquareMeter = 1361.0;
    sky.moon.earthCenteredPositionMeters = addVectors(surfacePositionMeters, scaleVector(direction, distanceMeters));
    const auto moonToSun = addVectors(scaleVector(direction, -std::cos(phase)), {0.0, 0.0, std::sin(phase)});
    sky.earthCenteredSunPositionMeters =
        addVectors(sky.moon.earthCenteredPositionMeters, scaleVector(moonToSun, astronomicalUnitMeters));
    return sky;
}

LunarSurfaceLight illuminate(const PlanetSkyAstronomyState& sky, double radiusMeters = earthRadiusMeters) {
    return evaluateLunarSurfaceLight(sky, surfacePositionMeters, vertical, radiusMeters);
}

bool verifyPhaseAndDistance() {
    const auto gibbousSky = arrangeMoon(5.0);
    const auto gibbous = illuminate(gibbousSky);
    const auto quarter = illuminate(arrangeMoon(90.0));
    const auto crescent = illuminate(arrangeMoon(135.0));
    const auto thinCrescent = illuminate(arrangeMoon(179.0));
    const auto tightYoungCrescent = illuminate(arrangeMoon(174.5, 19'000'000.0));
    const auto darkYoungMoon = illuminate(arrangeMoon(175.0, 19'000'000.0));
    const auto newMoon = illuminate(arrangeMoon(180.0));
    const auto distant = illuminate(arrangeMoon(5.0, 2.0 * modernDistanceMeters));
    const auto earlyReference = illuminate(arrangeMoon(30.0));
    const auto young = illuminate(arrangeMoon(30.0, 19'000'000.0));
    auto faintSolarSky = gibbousSky;
    faintSolarSky.planet.solarConstantWattsPerSquareMeter *= 0.5;
    const auto faintSolar = illuminate(faintSolarSky);

    // Independent disk radiometry at the nominal range (A_g=0.12, E_sun=1361).
    // For 5, 90 and 135 degrees the published visual phase law gives about
    // 0.887, 0.091 and 0.012 of the nominal full-disk reference respectively.
    constexpr double fullPhaseIrradiance = 0.00333640;
    const double gibbousIrradiance = gibbous.facingMoonWattsPerSquareMeter;
    const double quarterIrradiance = quarter.facingMoonWattsPerSquareMeter;
    const double crescentIrradiance = crescent.facingMoonWattsPerSquareMeter;
    const double quarterRelative = quarterIrradiance / fullPhaseIrradiance;
    const double crescentRelative = crescentIrradiance / fullPhaseIrradiance;
    const double distanceRatio = gibbousIrradiance / distant.facingMoonWattsPerSquareMeter;
    std::printf(
        "[moonlight] Near full %.9f W/m2; quarter %.9f W/m2; crescent %.9f W/m2; doubled distance ratio %.5f.\n",
        gibbousIrradiance, quarterIrradiance, crescentIrradiance, distanceRatio);
    return std::abs(gibbousIrradiance / fullPhaseIrradiance - 0.887) < 0.02 &&
           std::abs(quarterRelative - 0.091) < 0.003 && std::abs(crescentRelative - 0.012) < 0.001 &&
           thinCrescent.facingMoonWattsPerSquareMeter > 0.0 &&
           thinCrescent.facingMoonWattsPerSquareMeter < crescentIrradiance &&
           tightYoungCrescent.facingMoonWattsPerSquareMeter > 0.0 &&
           darkYoungMoon.facingMoonWattsPerSquareMeter == 0.0 && newMoon.facingMoonWattsPerSquareMeter == 0.0 &&
           newMoon.ontoSurfaceWattsPerSquareMeter == 0.0 && std::abs(distanceRatio - 4.0) < 0.02 &&
           young.facingMoonWattsPerSquareMeter > 350.0 * earlyReference.facingMoonWattsPerSquareMeter &&
           faintSolar.facingMoonWattsPerSquareMeter == 0.5 * gibbousIrradiance;
}

bool verifyHorizonAndSurfaceOrientation() {
    const auto sky = arrangeMoon(10.0);
    const auto zenith = illuminate(sky);
    const auto onHorizon = illuminate(arrangeMoon(10.0, modernDistanceMeters, 0.0));
    const auto belowHorizon = illuminate(arrangeMoon(10.0, modernDistanceMeters, -0.5));
    const auto tilted =
        evaluateLunarSurfaceLight(sky, surfacePositionMeters, {0.5, 0.0, std::sqrt(0.75)}, earthRadiusMeters);
    const auto back = evaluateLunarSurfaceLight(sky, surfacePositionMeters, {-1.0, 0.0, 0.0}, earthRadiusMeters);
    const auto facingHorizonRatio = onHorizon.facingMoonWattsPerSquareMeter / zenith.facingMoonWattsPerSquareMeter;
    return zenith.facingMoonWattsPerSquareMeter > 0.0 && std::abs(facingHorizonRatio - 0.5) < 0.003 &&
           onHorizon.ontoSurfaceWattsPerSquareMeter > 0.0 &&
           onHorizon.ontoSurfaceWattsPerSquareMeter < 0.005 * onHorizon.facingMoonWattsPerSquareMeter &&
           belowHorizon.facingMoonWattsPerSquareMeter == 0.0 && belowHorizon.ontoSurfaceWattsPerSquareMeter == 0.0 &&
           std::abs(tilted.ontoSurfaceWattsPerSquareMeter / zenith.ontoSurfaceWattsPerSquareMeter - 0.5) < 0.005 &&
           back.ontoSurfaceWattsPerSquareMeter == 0.0 &&
           back.facingMoonWattsPerSquareMeter == zenith.facingMoonWattsPerSquareMeter;
}

bool verifyEclipseTransmission() {
    const auto totalSky = arrangeMoon(0.0);
    const auto partialSky = arrangeMoon(0.75);
    const auto penumbralSky = arrangeMoon(1.15);
    const auto total = illuminate(totalSky);
    const auto partial = illuminate(partialSky);
    const auto penumbral = illuminate(penumbralSky);
    // Keep source geometry fixed and shrink the opaque sphere past the limit
    // of occultation to isolate the effect of the shadow on the same samples.
    constexpr double noEclipseRadiusMeters = 1'000'000.0;
    const auto unobscuredPartial = illuminate(partialSky, noEclipseRadiusMeters);
    const auto unobscuredPenumbral = illuminate(penumbralSky, noEclipseRadiusMeters);
    const double partialTransmission =
        partial.facingMoonWattsPerSquareMeter / unobscuredPartial.facingMoonWattsPerSquareMeter;
    const double penumbralTransmission =
        penumbral.facingMoonWattsPerSquareMeter / unobscuredPenumbral.facingMoonWattsPerSquareMeter;
    std::printf("[moonlight] Total %.9f W/m2; partial transmission %.6f; penumbral transmission %.6f.\n",
                total.facingMoonWattsPerSquareMeter, partialTransmission, penumbralTransmission);
    return evaluateLunarEclipse(totalSky, earthRadiusMeters) == LunarEclipseKind::Total &&
           evaluateLunarEclipse(partialSky, earthRadiusMeters) == LunarEclipseKind::Partial &&
           evaluateLunarEclipse(penumbralSky, earthRadiusMeters) == LunarEclipseKind::Penumbral &&
           total.facingMoonWattsPerSquareMeter == 0.0 && total.ontoSurfaceWattsPerSquareMeter == 0.0 &&
           partialTransmission > 0.15 && partialTransmission < 0.25 && penumbralTransmission > partialTransmission &&
           penumbralTransmission < 1.0;
}

bool verifyMoonlightAtConfirmedClock() {
    constexpr double generationEndSeconds = 4.5e9 * chronology::secondsPerJulianYear;
    constexpr double totalEclipseSeconds = 3277.5 * 3600.0;
    constexpr double normalNightSeconds = totalEclipseSeconds + chronology::secondsPerJulianDay;
    const auto configuration = makePostImpactOrbitConfiguration();
    const auto evaluateUnderMoon = [&](const time::SimulationClock& clock) {
        const auto sky = evaluatePlanetSkyAstronomy(configuration, clock);
        const auto radialDirection = normalizeVector(sky.moon.earthCenteredPositionMeters);
        return evaluateLunarSurfaceLight(sky, scaleVector(radialDirection, earthRadiusMeters), radialDirection,
                                         earthRadiusMeters);
    };
    const auto total = evaluateUnderMoon({generationEndSeconds, totalEclipseSeconds});
    const auto normal = evaluateUnderMoon({generationEndSeconds, normalNightSeconds});
    const auto sameInstant = evaluateUnderMoon({generationEndSeconds + 32.0, normalNightSeconds - 32.0});
    return total.ontoSurfaceWattsPerSquareMeter == 0.0 && normal.ontoSurfaceWattsPerSquareMeter > 0.002 &&
           normal.ontoSurfaceWattsPerSquareMeter == sameInstant.ontoSurfaceWattsPerSquareMeter &&
           normal.facingMoonWattsPerSquareMeter == sameInstant.facingMoonWattsPerSquareMeter &&
           computeVectorLength(subtractVectors(normal.directionUnit, sameInstant.directionUnit)) == 0.0;
}

} // namespace

int runLunarSurfaceLightTests() {
    const bool phaseAndDistance = verifyPhaseAndDistance();
    const bool surface = verifyHorizonAndSurfaceOrientation();
    const bool eclipse = verifyEclipseTransmission();
    const bool confirmedClock = verifyMoonlightAtConfirmedClock();
    std::printf(
        "[moonlight] Phase and distance %s, local horizon and surface %s, weighted eclipse %s, confirmed clock %s.\n",
        phaseAndDistance ? "PASS" : "FAIL", surface ? "PASS" : "FAIL", eclipse ? "PASS" : "FAIL",
        confirmedClock ? "PASS" : "FAIL");
    return phaseAndDistance && surface && eclipse && confirmedClock ? 0 : 1;
}

} // namespace derivean::simulation::test
