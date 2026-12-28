#pragma once

#include "analytical-contouring/schema/AnalyticalConvexSolid.hpp"
#include "analytical-contouring/schema/AnalyticalHalfSpacePlane.hpp"
#include "analytical-contouring/schema/AnalyticalStratifiedField.hpp"
#include "dual-contouring/schema/HermiteEdgeCrossing.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::analyticalContouring {

// Evaluate the signed Euclidean distance from queryPointMeters to one analytical boundary half-space plane.
[[nodiscard]] double evaluateAnalyticalPlaneDistanceMeters(const AnalyticalHalfSpacePlane& boundaryPlane,
                                                           glm::dvec3 queryPointMeters) noexcept;

// Evaluate the exact analytical signed distance to one convex half-space intersection (< 0 inside solid).
[[nodiscard]] double evaluateAnalyticalConvexSolidDistanceMeters(const AnalyticalConvexSolid& convexSolid,
                                                                 glm::dvec3 queryPointMeters) noexcept;

// Evaluate the exact piecewise-planar CSG signed distance of a stratified field (< 0 inside solid, >= 0 air).
[[nodiscard]] double evaluateAnalyticalStratifiedSignedDistanceMeters(const AnalyticalStratifiedField& stratifiedField,
                                                                      glm::dvec3 queryPointMeters) noexcept;

// Evaluate the exact active boundary plane outward unit normal at queryPointMeters without finite differences.
[[nodiscard]] glm::dvec3 evaluateAnalyticalStratifiedUnitNormal(const AnalyticalStratifiedField& stratifiedField,
                                                                glm::dvec3 queryPointMeters) noexcept;

// Compute the exact closed-form Hermite edge crossing and analytical boundary plane normal along [startPoint, endPoint]
// using 1D Cyrus-Beck interval clipping and boolean difference across solid blocks and void cavities.
[[nodiscard]] dualContouring::HermiteEdgeCrossing intersectSegmentWithAnalyticalStratifiedField(
    const AnalyticalStratifiedField& stratifiedField, glm::dvec3 startPointMeters, glm::dvec3 endPointMeters);

} // namespace derivean::engine::analyticalContouring
