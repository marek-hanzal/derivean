#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ComputeSolarDiscOccultation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

namespace {

math::Vector3Double highestDiscDirection(const math::Vector3Double& center, double cosineRadius, double sineRadius,
    const math::Vector3Double& up) noexcept {
    using namespace math;
    if (computeDotProduct(center, up) >= cosineRadius) return up;
    return addVectors(scaleVector(center, cosineRadius),
        scaleVector(normalizeVector(projectOntoTangentPlane(up, center)), sineRadius));
}

bool isOccultedRegionAboveHorizon(const SolarDiscOccultation& observation,
    const math::Vector3Double& observerToMoon, const math::Vector3Double& up, double horizonAltitudeSine) noexcept {
    using namespace math;
    const auto& sun = observation.sunDirectionUnit;
    const double solarSineRadius = std::sin(observation.solarAngularRadiusRadians);
    const double solarCosineRadius = std::cos(observation.solarAngularRadiusRadians);
    const auto highestSolarDirection = highestDiscDirection(sun, solarCosineRadius, solarSineRadius, up);
    if (computeDotProduct(highestSolarDirection, up) <= horizonAltitudeSine) return false;
    if (observation.kind == SolarDiscOccultationKind::Total) return true;

    const double moonDistanceMeters = computeVectorLength(observerToMoon);
    const auto moon = scaleVector(observerToMoon, 1.0 / moonDistanceMeters);
    const double lunarSineRadius = lunarMeanRadiusMeters / moonDistanceMeters;
    const double lunarCosineRadius = std::sqrt(1.0 - lunarSineRadius * lunarSineRadius);
    const auto highestLunarDirection = highestDiscDirection(moon, lunarCosineRadius, lunarSineRadius, up);
    if (computeDotProduct(highestLunarDirection, up) <= horizonAltitudeSine) return false;
    if (observation.kind == SolarDiscOccultationKind::Annular) return true;

    // The highest ray in a partial overlap is either one disk's highest ray
    // inside the other disk, or one of the two intersections of their rims.
    if (computeDotProduct(highestSolarDirection, moon) >= lunarCosineRadius ||
        computeDotProduct(highestLunarDirection, sun) >= solarCosineRadius) return true;
    const auto planeNormal = computeCrossProduct(sun, moon);
    const double sineSeparation = computeVectorLength(planeNormal);
    if (sineSeparation == 0.0) return false;
    const auto unitNormal = scaleVector(planeNormal, 1.0 / sineSeparation);
    const auto towardMoon = computeCrossProduct(unitNormal, sun);
    const double cosineSeparation = computeDotProduct(sun, moon);
    // Express the cosine differences through sine terms to keep precision at close alignment.
    const double radiusCosineDifference = (solarSineRadius - lunarSineRadius) * (solarSineRadius + lunarSineRadius) /
        (lunarCosineRadius + solarCosineRadius);
    const double towardMoonComponent = radiusCosineDifference / sineSeparation +
        solarCosineRadius * sineSeparation / (1.0 + cosineSeparation);
    const auto intersectionMidpoint = addVectors(scaleVector(sun, solarCosineRadius),
        scaleVector(towardMoon, towardMoonComponent));
    const double normalComponent = std::sqrt(std::max(0.0,
        solarSineRadius * solarSineRadius - towardMoonComponent * towardMoonComponent));
    const double highestIntersectionSine = computeDotProduct(intersectionMidpoint, up) +
        normalComponent * std::abs(computeDotProduct(unitNormal, up));
    return highestIntersectionSine > horizonAltitudeSine;
}

} // namespace

SolarDiscOccultation observeSolarEclipse(const PlanetSkyAstronomyState& sky,
    const math::Vector3Double& observerPositionMeters, double planetRadiusMeters) noexcept {
    using namespace math;
    const auto observerToMoon = subtractVectors(sky.moon.earthCenteredPositionMeters, observerPositionMeters);
    auto observation = computeSolarDiscOccultation(
        subtractVectors(sky.earthCenteredSunPositionMeters, observerPositionMeters),
        observerToMoon, lunarMeanRadiusMeters);
    if (observation.kind == SolarDiscOccultationKind::None) return observation;

    const double observerDistanceMeters = computeVectorLength(observerPositionMeters);
    if (observerDistanceMeters > 0.0 && std::isfinite(observerDistanceMeters) && planetRadiusMeters > 0.0) {
        // Treat positions below the reference sphere as lying on their local horizon.
        const double horizonCosine = std::min(1.0, planetRadiusMeters / observerDistanceMeters);
        const double horizonAltitudeSine = -std::sqrt(1.0 - horizonCosine * horizonCosine);
        const auto up = scaleVector(observerPositionMeters, 1.0 / observerDistanceMeters);
        if (isOccultedRegionAboveHorizon(observation, observerToMoon, up, horizonAltitudeSine)) return observation;
    }
    observation.kind = SolarDiscOccultationKind::None;
    observation.obscuredSolarDiscFraction = 0.0;
    return observation;
}

} // namespace derivean::simulation::astronomy
