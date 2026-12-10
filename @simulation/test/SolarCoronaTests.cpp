#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "solar-corona/fn/EvaluateSolarCorona.hpp"
#include "solar-corona/fn/SampleCoronalElectronDensity.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

namespace {

using namespace astronomy;
using namespace math;

constexpr double radiansPerDegree = std::numbers::pi / 180.0;

bool isClose(const Vector3Double& actual, const Vector3Double& expected) noexcept {
    return computeVectorLength(subtractVectors(actual, expected)) < 1.0e-13;
}

bool verifyFrameAndClock() {
    // Independent IAU Euler rotations written in DeRivean's Y-up frame at zero Earth spin.
    const Vector3Double expectedPrime{-0.1506580346458434, 0.4381360510214347, -0.8861935214116580};
    const Vector3Double expectedLongitude{-0.9809851065290282, 0.0446896646013847, 0.1888678232151969};
    const Vector3Double expectedNorth{0.1223534934723278, 0.8977971010607901, 0.4230720836476433};
    const auto boundary = chronology::planetGenerationEnd;
    const auto anchor = evaluateSolarCorona(boundary, 0.0);
    const auto nextDay = evaluateSolarCorona({boundary.epochSeconds, chronology::secondsPerJulianDay}, 0.0);
    const auto spinQuarter = evaluateSolarCorona(boundary, std::numbers::pi / 2.0);
    const auto reSplit = evaluateSolarCorona({boundary.epochSeconds + 32.0, -31.875}, 0.0);
    const auto shortAdvance = evaluateSolarCorona({boundary.epochSeconds, 0.125}, 0.0);
    const auto previous = evaluateSolarCorona({boundary.epochSeconds, -0.125}, 0.0);

    const double solarRotationPerDay = 14.1844 * radiansPerDegree;
    const auto nextPrime = addVectors(scaleVector(expectedPrime, std::cos(solarRotationPerDay)),
                                      scaleVector(expectedLongitude, std::sin(solarRotationPerDay)));
    const auto configuration = makePostImpactOrbitConfiguration();
    const auto sky = evaluatePlanetSkyAstronomy(configuration, boundary);
    const auto matching = evaluateSolarCorona(boundary, sky.planet.wrappedSpinPhaseRadians);
    auto volumeConfiguration = configuration;
    volumeConfiguration.modernSolarCoronaDensityModel = SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    const auto volume = evaluatePlanetSkyAstronomy(volumeConfiguration, boundary).solarCorona;
    const auto earlyVolume =
        evaluatePlanetSkyAstronomy(volumeConfiguration, {boundary.epochSeconds, -0.125}).solarCorona;
    return isClose(anchor.primeMeridianDirectionUnit, expectedPrime) &&
           isClose(anchor.positiveLongitudeDirectionUnit, expectedLongitude) &&
           isClose(anchor.northDirectionUnit, expectedNorth) &&
           isClose(computeCrossProduct(anchor.primeMeridianDirectionUnit, anchor.positiveLongitudeDirectionUnit),
                   anchor.northDirectionUnit) &&
           std::abs(anchor.wrappedPrimeMeridianAngleRadians - 84.176 * radiansPerDegree) < 1.0e-14 &&
           isClose(nextDay.primeMeridianDirectionUnit, nextPrime) &&
           isClose(nextDay.northDirectionUnit, expectedNorth) &&
           isClose(spinQuarter.northDirectionUnit,
                   {-expectedNorth.coordinateZ, expectedNorth.coordinateY, expectedNorth.coordinateX}) &&
           isClose(reSplit.primeMeridianDirectionUnit, shortAdvance.primeMeridianDirectionUnit) &&
           reSplit.wrappedPrimeMeridianAngleRadians == shortAdvance.wrappedPrimeMeridianAngleRadians &&
           shortAdvance.wrappedPrimeMeridianAngleRadians > anchor.wrappedPrimeMeridianAngleRadians &&
           previous.wrappedPrimeMeridianAngleRadians < anchor.wrappedPrimeMeridianAngleRadians &&
           previous.densityModel == SolarCoronaDensityModel::Unavailable &&
           sky.solarCorona.densityModel == SolarCoronaDensityModel::SaitoQuietSun &&
           volume.densityModel == SolarCoronaDensityModel::PredictiveScienceEclipse2020 &&
           earlyVolume.densityModel == SolarCoronaDensityModel::Unavailable &&
           isClose(volume.primeMeridianDirectionUnit, matching.primeMeridianDirectionUnit) &&
           isClose(sky.solarCorona.primeMeridianDirectionUnit, matching.primeMeridianDirectionUnit) &&
           isClose(sky.solarCorona.northDirectionUnit, matching.northDirectionUnit);
}

bool verifyRadialBoundaries() {
    const auto boundary = chronology::planetGenerationEnd;
    // Sample both shell edges with rotated vectors rather than Cartesian axes.
    for (int hour = 0; hour < 48; ++hour) {
        const auto corona = evaluateSolarCorona({boundary.epochSeconds, hour * 3600.0}, hour * 0.13);
        const auto direction = addVectors(scaleVector(corona.primeMeridianDirectionUnit, std::sqrt(0.75)),
                                          scaleVector(corona.northDirectionUnit, 0.5));
        const auto inner =
            sampleCoronalElectronsPerCubicMeter(corona, scaleVector(direction, 1.05 * nominalSolarRadiusMeters));
        const auto outer =
            sampleCoronalElectronsPerCubicMeter(corona, scaleVector(direction, 3.0 * nominalSolarRadiusMeters));
        if (!inner || !outer || *inner <= *outer || *outer <= 0.0) {
            return false;
        }
    }
    return true;
}

bool verifyDensities() {
    const auto boundary = chronology::planetGenerationEnd;
    const auto modern = evaluateSolarCorona(boundary, 0.0);
    const auto earlier = evaluateSolarCorona({boundary.epochSeconds, -0.125}, 0.0);
    constexpr double radiusMeters = 2.0 * nominalSolarRadiusMeters;
    const auto equator = scaleVector(modern.primeMeridianDirectionUnit, radiusMeters);
    const auto eastEquator = scaleVector(modern.positiveLongitudeDirectionUnit, radiusMeters);
    const auto north = scaleVector(modern.northDirectionUnit, radiusMeters);
    const auto northThirty = addVectors(scaleVector(equator, std::sqrt(0.75)), scaleVector(north, 0.5));
    const auto equatorialDensity = sampleCoronalElectronsPerCubicMeter(modern, equator);
    const auto rotatedDensity = sampleCoronalElectronsPerCubicMeter(modern, eastEquator);
    const auto polarDensity = sampleCoronalElectronsPerCubicMeter(modern, north);
    const auto southDensity = sampleCoronalElectronsPerCubicMeter(modern, scaleVector(north, -1.0));
    const auto thirtyDegreeDensity = sampleCoronalElectronsPerCubicMeter(modern, northThirty);
    if (!equatorialDensity || !rotatedDensity || !polarDensity || !southDensity || !thirtyDegreeDensity) {
        return false;
    }

    const auto relativeError = [](double actual, double expected) {
        return std::abs(actual / expected - 1.0);
    };
    const auto inner = sampleCoronalElectronsPerCubicMeter(modern, scaleVector(equator, 1.06 / 2.0));
    const auto outer = sampleCoronalElectronsPerCubicMeter(modern, scaleVector(equator, 2.95 / 2.0));
    std::printf("[solar-corona] At two solar radii, equator %.8g, latitude 30 %.8g, pole %.8g electrons/m3.\n",
                *equatorialDensity, *thirtyDegreeDensity, *polarDensity);
    return relativeError(*equatorialDensity, 2.91717447101487e12) < 1.0e-7 &&
           relativeError(*thirtyDegreeDensity, 1.42958947955979e12) < 1.0e-12 &&
           relativeError(*polarDensity, 1.25794982910156e11) < 1.0e-12 &&
           relativeError(*rotatedDensity, *equatorialDensity) < 1.0e-7 && *southDensity == *polarDensity && inner &&
           outer && *inner > *equatorialDensity && *outer < *equatorialDensity &&
           !sampleCoronalElectronsPerCubicMeter(earlier, equator) &&
           !sampleCoronalElectronsPerCubicMeter(modern, scaleVector(equator, 0.52)) &&
           !sampleCoronalElectronsPerCubicMeter(modern, scaleVector(equator, 1.51));
}

} // namespace

int runSolarCoronaTests() {
    const bool frame = verifyFrameAndClock();
    const bool density = verifyDensities() && verifyRadialBoundaries();
    std::printf("[solar-corona] Frame and clock %s; density and validity %s.\n", frame ? "PASS" : "FAIL",
                density ? "PASS" : "FAIL");
    return frame && density ? 0 : 1;
}

} // namespace derivean::simulation::test
