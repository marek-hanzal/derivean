#include "SimulationTestSupport.hpp"

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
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
    // Independent IAU Euler rotations written in DeRivean's Y-up frame at zero Earth spin, anchored at J2000.0.
    const Vector3Double expectedPrime{-0.1506580346458434, 0.4381360510214347, -0.8861935214116580};
    const Vector3Double expectedLongitude{-0.9809851065290282, 0.0446896646013847, 0.1888678232151969};
    const Vector3Double expectedNorth{0.1223534934723278, 0.8977971010607901, 0.4230720836476433};
    const time::SimulationClock j2000Anchor{chronology::planetGenerationEnd.epochSeconds,
                                            solsticeOffsetBeforeJ2000Seconds};
    const auto anchor = evaluateSolarCorona(j2000Anchor, 0.0);
    const auto nextDay = evaluateSolarCorona(
        {j2000Anchor.epochSeconds, j2000Anchor.localSeconds + chronology::secondsPerJulianDay}, 0.0);
    const auto spinQuarter = evaluateSolarCorona(j2000Anchor, std::numbers::pi / 2.0);
    const auto reSplit = evaluateSolarCorona({j2000Anchor.epochSeconds + 32.0, j2000Anchor.localSeconds - 31.875}, 0.0);
    const auto shortAdvance = evaluateSolarCorona({j2000Anchor.epochSeconds, j2000Anchor.localSeconds + 0.125}, 0.0);
    const auto previous = evaluateSolarCorona({j2000Anchor.epochSeconds, j2000Anchor.localSeconds - 0.125}, 0.0);

    const double solarRotationPerDay = 14.1844 * radiansPerDegree;
    const auto nextPrime = addVectors(scaleVector(expectedPrime, std::cos(solarRotationPerDay)),
                                      scaleVector(expectedLongitude, std::sin(solarRotationPerDay)));
    const auto configuration = makeInitialOrbitConfiguration();
    const auto sky = evaluatePlanetSkyAstronomy(configuration, j2000Anchor);
    const auto matching = evaluateSolarCorona(j2000Anchor, sky.planet.wrappedSpinPhaseRadians,
                                              SolarCoronaDensityModel::PredictiveScienceEclipse2020,
                                              configuration.initialEpochAgeSeconds);
    // Verify non-zero initialEpochAgeSeconds shifts Carrington rotation consistently with geological age.
    auto shiftedConfiguration = configuration;
    shiftedConfiguration.initialEpochAgeSeconds = 10'000.0;
    const time::SimulationClock shiftedClock{j2000Anchor.epochSeconds, j2000Anchor.localSeconds - 10'000.0};
    const auto shiftedSky = evaluatePlanetSkyAstronomy(shiftedConfiguration, shiftedClock);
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
           isClose(sky.solarCorona.primeMeridianDirectionUnit, matching.primeMeridianDirectionUnit) &&
           isClose(sky.solarCorona.northDirectionUnit, matching.northDirectionUnit) &&
           std::abs(shiftedSky.solarCorona.wrappedPrimeMeridianAngleRadians -
                    sky.solarCorona.wrappedPrimeMeridianAngleRadians) < 1.0e-13;
}

} // namespace

int runSolarCoronaTests() {
    const bool frame = verifyFrameAndClock();
    int failureCount = 0;
    requireSimulationCondition(failureCount, frame, "Solar corona frame and clock match the rotation reference");
    return failureCount;
}

} // namespace derivean::simulation::test
