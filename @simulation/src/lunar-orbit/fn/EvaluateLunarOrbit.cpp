#include "lunar-orbit/fn/EvaluateLunarOrbit.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "double-double/fn/DoubleDoubleOperations.hpp"
#include "kepler-orbit/fn/SolveEccentricAnomaly.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/constant/AngularConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "tidal-orbit/schema/LunarTidalTrajectory.hpp"

#include <cmath>

namespace derivean::simulation::astronomy {
namespace {

double wrapLunarAngle(const doubleDouble::DoubleDoubleValue& angle) noexcept {
    return doubleDouble::convertWrappedAngleToMinusPiPiDouble(doubleDouble::wrapAngleToMinusPiPiDoubleDouble(angle));
}

} // namespace

LunarOrbitState evaluateLunarOrbit(const LunarTidalTrajectory& trajectory, double semimajorAxisMeters,
                                   double axialObliquityRadians, double earthSpinPhaseRadians) noexcept {
    using namespace doubleDouble;
    using namespace math;
    constexpr double radiansPerDegree = fullRevolutionRadians / 360.0;
    const auto evaluatePrecessingAngle = [&](double initialAngleDegrees, double signedPeriodDays) {
        const auto revolutions =
            divideDoubleDouble(trajectory.equivalentPrecessionSeconds,
                               makeDoubleDouble(signedPeriodDays * chronology::secondsPerJulianDay));
        return wrapLunarAngle(addDoubleDouble(makeDoubleDouble(initialAngleDegrees * radiansPerDegree),
                                              wrapRevolutionsToMinusPiPiDoubleDouble(revolutions)));
    };
    const double meanLongitude =
        wrapLunarAngle(addDoubleDouble(makeDoubleDouble(initialLunarMeanLongitudeDegrees * radiansPerDegree),
                                       wrapAngleToMinusPiPiDoubleDouble(trajectory.meanLongitudeAdvanceRadians)));
    const double perigee = evaluatePrecessingAngle(initialLunarMeanLongitudeDegrees - initialLunarMeanAnomalyDegrees,
                                                   referenceLunarApsidalPeriodDays);
    const double ascendingNode = evaluatePrecessingAngle(
        initialLunarMeanLongitudeDegrees - initialLunarArgumentOfLatitudeDegrees, -referenceLunarNodalPeriodDays);
    const double meanAnomaly = std::remainder(meanLongitude - perigee, fullRevolutionRadians);
    const double argumentOfPerigee = perigee - ascendingNode;
    const double eccentricAnomaly = solveEccentricAnomaly(meanAnomaly, lunarOrbitEccentricity);
    const double sineNode = std::sin(ascendingNode);
    const double cosineNode = std::cos(ascendingNode);
    const double sineInclination = std::sin(lunarOrbitInclinationRadians);
    const double cosineInclination = std::cos(lunarOrbitInclinationRadians);
    const Vector3Double alongNode{cosineNode, sineNode, 0.0};
    const Vector3Double acrossNode{-sineNode * cosineInclination, cosineNode * cosineInclination, sineInclination};
    const auto inOrbitPlane = [&](double along, double across) {
        return addVectors(scaleVector(alongNode, along), scaleVector(acrossNode, across));
    };
    const double alongEllipse = semimajorAxisMeters * (std::cos(eccentricAnomaly) - lunarOrbitEccentricity);
    const double acrossEllipse = semimajorAxisMeters *
                                 std::sqrt(1.0 - lunarOrbitEccentricity * lunarOrbitEccentricity) *
                                 std::sin(eccentricAnomaly);
    const double sinePerigee = std::sin(argumentOfPerigee);
    const double cosinePerigee = std::cos(argumentOfPerigee);
    const auto eclipticPosition = inOrbitPlane(alongEllipse * cosinePerigee - acrossEllipse * sinePerigee,
                                               alongEllipse * sinePerigee + acrossEllipse * cosinePerigee);

    const double sineObliquity = std::sin(axialObliquityRadians);
    const double cosineObliquity = std::cos(axialObliquityRadians);
    const double sineSpin = std::sin(earthSpinPhaseRadians);
    const double cosineSpin = std::cos(earthSpinPhaseRadians);
    const auto toPlanetFixed = [&](Vector3Double ecliptic) {
        const double equatorialEast = cosineObliquity * ecliptic.coordinateY - sineObliquity * ecliptic.coordinateZ;
        return Vector3Double{cosineSpin * ecliptic.coordinateX + sineSpin * equatorialEast,
                             sineObliquity * ecliptic.coordinateY + cosineObliquity * ecliptic.coordinateZ,
                             sineSpin * ecliptic.coordinateX - cosineSpin * equatorialEast};
    };

    // Mean Earth orientation. The Moon spins at the mean orbital rate, so the
    // eccentric orbit produces longitudinal optical libration about its near side.
    const double argumentOfMeanLatitude = meanLongitude - ascendingNode;
    return {
        .earthCenteredPositionMeters = toPlanetFixed(eclipticPosition),
        .northDirectionUnit = toPlanetFixed(computeCrossProduct(alongNode, acrossNode)),
        .primeMeridianDirectionUnit =
            toPlanetFixed(inOrbitPlane(-std::cos(argumentOfMeanLatitude), -std::sin(argumentOfMeanLatitude))),
        .eclipticLongitudeRadians = std::atan2(eclipticPosition.coordinateY, eclipticPosition.coordinateX),
        .siderealPeriodSeconds =
            (std::isfinite(trajectory.meanMotionRadiansPerSecond) && trajectory.meanMotionRadiansPerSecond > 0.0)
                ? (fullRevolutionRadians / trajectory.meanMotionRadiansPerSecond)
                : 0.0,
    };
}

} // namespace derivean::simulation::astronomy
