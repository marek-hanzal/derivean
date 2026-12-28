#pragma once

#include "brittle-discontinuity/schema/DiscontinuityDisplacementSample.hpp"
#include "brittle-discontinuity/schema/PreparedShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Exact analytical surface displacement of a finite rectangular shear/tensile dislocation in a homogeneous isotropic
// elastic half-space (Okada 1985, BSSA 75(4):1135-1154, Section 3, Eqs. 24-30, Table 2; docs/credits.md).
// Coordinates follow Okada (1985) Fig. 1: strikeCoordinateMeters along strike (+x, [0, L]), upDipCoordinateMeters
// perpendicular to strike up-dip (+y), lowerEdgeDepthMeters d >= downDipWidthMeters * sin(dipAngleRadians).
[[nodiscard]] DiscontinuityDisplacementSample evaluateOkadaHalfSpaceDisplacement(
    double strikeCoordinateMeters, double upDipCoordinateMeters, double lowerEdgeDepthMeters, double dipAngleRadians,
    double strikeLengthMeters, double downDipWidthMeters, double poissonRatio, double strikeSlipMeters,
    double dipSlipMeters, double tensileOpeningMeters) noexcept;

// Fast Okada half-space displacement reusing tile-hoisted dip trigonometry and elastic modulus constants.
[[nodiscard]] DiscontinuityDisplacementSample evaluateOkadaHalfSpaceDisplacementPrepared(
    const PreparedShearDiscontinuityPlane& preparedPlane, double strikeCoordinateMeters,
    double upDipCoordinateMeters) noexcept;

// Evaluates a planet-anchored 3D ShearDiscontinuityPlane at any 3D point (queryOriginDirection, queryElevationMeters),
// projecting elevation along the dipping plane so an entire stratigraphic column is sharply cut at dipAngleRadians,
// plus localized crushed-zone brittle damage along the plane and optional flat-top compact support windowing.
[[nodiscard]] DiscontinuityDisplacementSample evaluateShearDiscontinuityPlaneAtPoint(
    const ShearDiscontinuityPlane& discontinuityPlane, const glm::dvec3& queryOriginDirection,
    double queryElevationMeters, double planetRadiusMeters) noexcept;

// Fast 3D ShearDiscontinuityPlane evaluation reusing tile-hoisted trigonometry and pre-normalized center direction.
[[nodiscard]] DiscontinuityDisplacementSample evaluatePreparedShearDiscontinuityPlaneAtPoint(
    const PreparedShearDiscontinuityPlane& preparedPlane, const glm::dvec3& queryUnitDirection,
    double queryElevationMeters, double safePlanetRadiusMeters) noexcept;

} // namespace derivean::engine::brittleDiscontinuity
