#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"

#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

// Planet-anchored finite rectangular 3D shear/tensile discontinuity plane
// (Okada 1985, BSSA 75(4):1135-1154, DOI 10.1785/BSSA0750041135; docs/credits.md).
// When supportCutoffRadiusMeters <= 0.0, evaluation uses the un-windowed exact analytical half-space solution.
struct ShearDiscontinuityPlane {
    glm::dvec3 centerOriginDirection{0.0, 1.0, 0.0};
    glm::dvec3 strikeUnitDirection{1.0, 0.0, 0.0};
    glm::dvec3 upDipHorizontalUnitDirection{0.0, 0.0, 1.0};
    glm::dvec3 radialUpUnitDirection{0.0, 1.0, 0.0};
    double referenceElevationMeters = 0.0;
    double strikeLengthMeters = 20'000.0;
    double downDipWidthMeters = 10'000.0;
    double lowerEdgeDepthMeters = 7'071.067811865475;
    double dipAngleRadians = 0.25 * std::numbers::pi;
    double strikeSlipMeters = 0.0;
    double dipSlipMeters = 0.0;
    double tensileOpeningMeters = 0.0;
    double poissonRatio = defaultElasticPoissonRatio;
    double crushedZoneHalfWidthMeters = 120.0;
    double crushedZonePeakDamageFraction = 0.60;
    double supportPlateauRadiusMeters = 0.0;
    double supportCutoffRadiusMeters = 0.0;
};

} // namespace derivean::engine::brittleDiscontinuity
