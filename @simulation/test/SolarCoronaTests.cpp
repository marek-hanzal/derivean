#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "solar-corona/fn/EvaluateSolarCorona.hpp"

#include <cmath>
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

} // namespace

int runSolarCoronaTests() {
    const bool frame = verifyFrameAndClock();
    int failureCount = 0;
    requireSimulationCondition(failureCount, frame, "Solar corona frame and clock match the rotation reference");
    return failureCount;
}

} // namespace derivean::simulation::test
