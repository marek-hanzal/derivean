#include "solar-eclipse/fn/ComputeSolarDiscOccultation.hpp"

#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

namespace {

double circularSegmentArea(double radius, double chordOffset) noexcept {
    const double cosineHalfAngle = std::clamp(chordOffset / radius, -1.0, 1.0);
    const double halfAngle = std::acos(cosineHalfAngle);
    return radius * radius * (halfAngle - std::sin(halfAngle) * cosineHalfAngle);
}

} // namespace

SolarDiscOccultation computeSolarDiscOccultation(const math::Vector3Double& observerToSunMeters,
                                                 const math::Vector3Double& observerToOcculterMeters,
                                                 double occulterRadiusMeters) noexcept {
    using namespace math;
    const double distanceToSunMeters = computeVectorLength(observerToSunMeters);
    if (!(distanceToSunMeters > nominalSolarRadiusMeters && std::isfinite(distanceToSunMeters))) {
        return {};
    }
    SolarDiscOccultation observation{
        .sunDirectionUnit = scaleVector(observerToSunMeters, 1.0 / distanceToSunMeters),
        .solarAngularRadiusRadians = std::asin(nominalSolarRadiusMeters / distanceToSunMeters),
    };
    const double distanceToOcculterMeters = computeVectorLength(observerToOcculterMeters);
    if (!(occulterRadiusMeters > 0.0 && distanceToOcculterMeters > occulterRadiusMeters &&
          distanceToOcculterMeters < distanceToSunMeters)) {
        return observation;
    }

    const auto occulterDirectionUnit = scaleVector(observerToOcculterMeters, 1.0 / distanceToOcculterMeters);
    const double separationRadians =
        std::atan2(computeVectorLength(computeCrossProduct(observation.sunDirectionUnit, occulterDirectionUnit)),
                   computeDotProduct(observation.sunDirectionUnit, occulterDirectionUnit));
    const double occulterAngularRadius = std::asin(occulterRadiusMeters / distanceToOcculterMeters);
    const double solarAngularRadius = observation.solarAngularRadiusRadians;
    if (separationRadians >= solarAngularRadius + occulterAngularRadius) {
        return observation;
    }
    if (occulterAngularRadius >= separationRadians + solarAngularRadius) {
        observation.kind = SolarDiscOccultationKind::Total;
        observation.obscuredSolarDiscFraction = 1.0;
        return observation;
    }

    // The overlap is the area of two circular segments in angular coordinates
    // (see credits). Scale to a unit solar disk before subtracting squared radii.
    const double occulterRadiusInSolarRadii = occulterAngularRadius / solarAngularRadius;
    if (solarAngularRadius >= separationRadians + occulterAngularRadius) {
        observation.kind = SolarDiscOccultationKind::Annular;
        observation.obscuredSolarDiscFraction = occulterRadiusInSolarRadii * occulterRadiusInSolarRadii;
        return observation;
    }
    const double separationInSolarRadii = separationRadians / solarAngularRadius;
    const double solarChordOffset =
        0.5 * (separationInSolarRadii +
               (1.0 - occulterRadiusInSolarRadii * occulterRadiusInSolarRadii) / separationInSolarRadii);
    const double overlap = circularSegmentArea(1.0, solarChordOffset) +
                           circularSegmentArea(occulterRadiusInSolarRadii, separationInSolarRadii - solarChordOffset);
    observation.kind = SolarDiscOccultationKind::Partial;
    observation.obscuredSolarDiscFraction = std::clamp(overlap / std::numbers::pi, 0.0, 1.0);
    return observation;
}

} // namespace derivean::simulation::astronomy
