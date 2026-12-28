#pragma once

#include "analytical-contouring/schema/AnalyticalHalfSpacePlane.hpp"
#include "analytical-contouring/schema/AnalyticalStratifiedField.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"
#include "dual-contouring/schema/QuadricSolution.hpp"

#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::analyticalContouring {

// Accumulate one weighted analytical boundary plane directly into a dualContouring::QuadricErrorFunction.
void accumulateWeightedAnalyticalPlane(dualContouring::QuadricErrorFunction& quadricErrorFunction,
                                       const AnalyticalHalfSpacePlane& boundaryPlane) noexcept;

// Solve exact multi-plane quadric vertex placement directly via dualContouring::solveQuadricErrorFunction
// (Ju et al. 2002; Schaefer and Warren 2002, TR02-408).
[[nodiscard]] dualContouring::QuadricSolution solveAnalyticalPlaneQuadric(
    std::span<const AnalyticalHalfSpacePlane> boundaryPlanes, glm::dvec3 cellMinimumMeters,
    glm::dvec3 cellMaximumMeters,
    double relativeSingularValueThreshold = dualContouring::defaultQuadricRelativeSingularValueThreshold,
    bool clampToCellBounds = true) noexcept;

// Construct the exact Band A 3D analytical stratified wall field corresponding 1:1 to a Band B
// CompiledStratigraphicShellBlock so Band A Dual Contouring and Band B shell raymarching share one authoritative
// horizon geometry.
[[nodiscard]] AnalyticalStratifiedField buildStratifiedWallAnalyticalField(
    const breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock, glm::dvec3 wallOriginMeters,
    glm::dvec3 wallOutwardUnitNormal, double wallHalfWidthMeters, double wallBackingDepthMeters);

} // namespace derivean::engine::analyticalContouring
