#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/schema/PlateBoundaryKinematics.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>

namespace derivean::simulation::tectonicPlates {

// Authoritative symmetric kinematic classification of a shared Voronoi edge between two distinct rigid plates
// (DeMets, Gordon & Argus 2010). Because both relativeVelocity = v_first - v_second and edgeUnitNormal (first ->
// second) reverse sign when swapping cell order, normalConvergenceMetersPerSecond is invariant to edge orientation:
// positive means convergence (subduction/collision), negative means divergence (spreading/rifting).
// Margins with relative speed below plateBoundaryMinimumRelativeSpeedMetersPerSecond classify as Stationary.
[[nodiscard]] inline PlateBoundaryKinematics evaluatePlateBoundaryEdgeKinematics(
    const sphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
    const math::Vector3Double& firstPlateAngularVelocityRadiansPerSecond,
    const math::Vector3Double& secondPlateAngularVelocityRadiansPerSecond) noexcept {
    const auto& edge = grid.edges[edgeIndex];
    const auto edgePositionMeters = math::scaleVector(edge.midpointDirection, grid.planetRadiusMeters);
    const auto firstVelocity = math::computeCrossProduct(firstPlateAngularVelocityRadiansPerSecond, edgePositionMeters);
    const auto secondVelocity =
        math::computeCrossProduct(secondPlateAngularVelocityRadiansPerSecond, edgePositionMeters);
    const auto relativeVelocity = math::subtractVectors(firstVelocity, secondVelocity);
    const auto edgeUnitNormal = math::normalizeVector(math::projectOntoTangentPlane(
        math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]),
        edge.midpointDirection));

    const double normalConvergence = math::computeDotProduct(relativeVelocity, edgeUnitNormal);
    const auto tangentialVector =
        math::subtractVectors(relativeVelocity, math::scaleVector(edgeUnitNormal, normalConvergence));
    const double tangentialSlip = math::computeVectorLength(tangentialVector);
    const double relativeSpeed = std::hypot(normalConvergence, tangentialSlip);

    PlateBoundaryKind boundaryKind = PlateBoundaryKind::Stationary;
    if (relativeSpeed >= plateBoundaryMinimumRelativeSpeedMetersPerSecond) {
        if (std::abs(normalConvergence) < plateBoundaryNormalToTangentialThreshold * tangentialSlip) {
            boundaryKind = PlateBoundaryKind::Transform;
        } else {
            boundaryKind = normalConvergence < 0.0 ? PlateBoundaryKind::Divergent : PlateBoundaryKind::Convergent;
        }
    }
    return PlateBoundaryKinematics{boundaryKind, normalConvergence, tangentialSlip};
}

void classifyTectonicPlateBoundaries(const sphere::VoronoiSphereGrid& grid,
                                     const std::unordered_map<std::uint32_t, std::size_t>& plateSlotByIdentifier,
                                     TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
