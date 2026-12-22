#include "solar-corona/fn/EvaluateSolarCorona.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "double-double/fn/DoubleDoubleOperations.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-orbit/constant/SolsticeEpochOffset.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

SolarCoronaState evaluateSolarCorona(const time::SimulationClock& confirmedClock, double wrappedEarthSpinPhaseRadians,
                                     SolarCoronaDensityModel densityModel, double initialEpochAgeSeconds) noexcept {
    using namespace doubleDouble;
    using namespace math;
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    // IAU Sun north pole and rigid Carrington rotation anchored to J2000.0 (Archinal et al. 2018 WGCCRE).
    constexpr double solarPoleRightAscensionRadians = 286.13 * radiansPerDegree;
    constexpr double solarPoleDeclinationRadians = 63.87 * radiansPerDegree;
    constexpr double referencePrimeMeridianDegrees = 84.176;
    static const auto revolutionsPerSecond = divideDoubleDouble(
        makeDoubleDouble(141'844.0), makeDoubleDouble(10'000.0 * 360.0 * chronology::secondsPerJulianDay));
    const auto geologicalAgeSeconds =
        addDoubleDouble(makeDoubleDouble(std::max(0.0, initialEpochAgeSeconds)),
                        makeDoubleDoubleFromSum(confirmedClock.epochSeconds, confirmedClock.localSeconds));
    const auto referenceJ2000Seconds = addDoubleDouble(makeDoubleDouble(chronology::planetGenerationEnd.epochSeconds),
                                                       makeDoubleDouble(solsticeOffsetBeforeJ2000Seconds));
    const auto offsetSeconds = subtractDoubleDouble(geologicalAgeSeconds, referenceJ2000Seconds);
    const auto revolutions =
        addDoubleDouble(divideDoubleDouble(makeDoubleDouble(referencePrimeMeridianDegrees), makeDoubleDouble(360.0)),
                        multiplyDoubleDouble(offsetSeconds, revolutionsPerSecond));
    const double primeMeridianAngle =
        convertWrappedAngleToMinusPiPiDouble(wrapRevolutionsToMinusPiPiDoubleDouble(revolutions));

    const double cosineRightAscension = std::cos(solarPoleRightAscensionRadians);
    const double sineRightAscension = std::sin(solarPoleRightAscensionRadians);
    const double cosineDeclination = std::cos(solarPoleDeclinationRadians);
    const Vector3Double celestialNorth{cosineDeclination * cosineRightAscension, cosineDeclination * sineRightAscension,
                                       std::sin(solarPoleDeclinationRadians)};
    const Vector3Double ascendingNode{-sineRightAscension, cosineRightAscension, 0.0};
    const auto primeMeridian =
        addVectors(scaleVector(ascendingNode, std::cos(primeMeridianAngle)),
                   scaleVector(computeCrossProduct(celestialNorth, ascendingNode), std::sin(primeMeridianAngle)));

    const double cosineEarthSpin = std::cos(wrappedEarthSpinPhaseRadians);
    const double sineEarthSpin = std::sin(wrappedEarthSpinPhaseRadians);
    const auto toPlanetFixed = [&](const Vector3Double& equatorial) -> Vector3Double {
        // J2000-like equatorial Z-up to the planet's Y-up frame, then undo Earth's spin.
        return {equatorial.coordinateX * cosineEarthSpin + equatorial.coordinateY * sineEarthSpin,
                equatorial.coordinateZ,
                equatorial.coordinateX * sineEarthSpin - equatorial.coordinateY * cosineEarthSpin};
    };
    return {
        .primeMeridianDirectionUnit = toPlanetFixed(primeMeridian),
        .positiveLongitudeDirectionUnit = toPlanetFixed(computeCrossProduct(celestialNorth, primeMeridian)),
        .northDirectionUnit = toPlanetFixed(celestialNorth),
        .wrappedPrimeMeridianAngleRadians = primeMeridianAngle,
        .densityModel = densityModel,
    };
}

} // namespace derivean::simulation::astronomy
