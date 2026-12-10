#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ComputeSolarDiscOccultation.hpp"

#include <cmath>

namespace derivean::simulation::astronomy {

namespace {

double signedConeDistanceMeters(double axialMeters, double radialMeters, double sineHalfAngle) noexcept {
    const double cosineHalfAngle = std::sqrt(1.0 - sineHalfAngle * sineHalfAngle);
    // Behind the tangent's endpoint the nearest point of the cone is its apex.
    if (axialMeters * cosineHalfAngle + radialMeters * sineHalfAngle < 0.0) {
        return std::hypot(axialMeters, radialMeters);
    }
    return radialMeters * cosineHalfAngle - axialMeters * sineHalfAngle;
}

} // namespace

LunarEclipseKind evaluateLunarEclipse(const PlanetSkyAstronomyState& sky, double planetRadiusMeters) noexcept {
    using namespace math;
    const double sunDistanceMeters = computeVectorLength(sky.earthCenteredSunPositionMeters);
    if (!(planetRadiusMeters > 0.0 && planetRadiusMeters < nominalSolarRadiusMeters &&
          sunDistanceMeters > nominalSolarRadiusMeters + planetRadiusMeters && std::isfinite(sunDistanceMeters))) {
        return LunarEclipseKind::None;
    }
    const auto shadowDirectionUnit = scaleVector(sky.earthCenteredSunPositionMeters, -1.0 / sunDistanceMeters);
    const auto& moonCenter = sky.moon.earthCenteredPositionMeters;
    const double axialMeters = computeDotProduct(moonCenter, shadowDirectionUnit);
    if (!(axialMeters > 0.0)) {
        return LunarEclipseKind::None;
    }
    const double radialMeters = computeVectorLength(computeCrossProduct(moonCenter, shadowDirectionUnit));

    // Common tangents of the Sun and Earth spheres define the umbra and penumbra
    // (NASA eclipse geometry, see credits). The Moon intersects a cone if its
    // center is less than one lunar radius from the cone's surface.
    const double umbraSineHalfAngle = (nominalSolarRadiusMeters - planetRadiusMeters) / sunDistanceMeters;
    const double umbraApexMeters = planetRadiusMeters / umbraSineHalfAngle;
    const double umbraDistance =
        signedConeDistanceMeters(umbraApexMeters - axialMeters, radialMeters, umbraSineHalfAngle);
    if (umbraDistance <= -lunarMeanRadiusMeters) {
        return LunarEclipseKind::Total;
    }
    if (umbraDistance < lunarMeanRadiusMeters) {
        return LunarEclipseKind::Partial;
    }

    const double penumbraSineHalfAngle = (nominalSolarRadiusMeters + planetRadiusMeters) / sunDistanceMeters;
    const double penumbraApexMeters = planetRadiusMeters / penumbraSineHalfAngle;
    const double penumbraDistance =
        signedConeDistanceMeters(penumbraApexMeters + axialMeters, radialMeters, penumbraSineHalfAngle);
    return penumbraDistance < lunarMeanRadiusMeters ? LunarEclipseKind::Penumbral : LunarEclipseKind::None;
}

double computeLunarDirectSunlightFraction(const PlanetSkyAstronomyState& sky,
                                          const math::Vector3Double& lunarSurfacePositionMeters,
                                          double planetRadiusMeters) noexcept {
    return 1.0 - computeSolarDiscOccultation(
                     math::subtractVectors(sky.earthCenteredSunPositionMeters, lunarSurfacePositionMeters),
                     math::scaleVector(lunarSurfacePositionMeters, -1.0), planetRadiusMeters)
                     .obscuredSolarDiscFraction;
}

} // namespace derivean::simulation::astronomy
