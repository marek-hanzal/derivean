#pragma once

#include "column-fracture/schema/CompactMembraneGeometry.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "column-fracture/schema/RigidPlateMultigridWorkspace.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture::detail {

// Deterministically groups fine Voronoi cells into strongly-connected 2-ring rigid-body aggregates (<= 14 cells),
// never crossing weak faults below strengthThreshold * maxEndpointStiffness. Strictly 1T == NT identical.
[[nodiscard]] std::uint32_t aggregateFineCellsByStrength(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                         const CompactMembraneGeometry& compactGeometry,
                                                         std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                         double strengthThreshold,
                                                         RigidPlateMultigridWorkspace& workspace,
                                                         std::vector<std::uint32_t>& aggregateByCellOut,
                                                         core::WorkQueue* workQueue);

// Deterministically groups coarse 3-DOF aggregates into strongly-connected 2-ring parent aggregates (<= maximumSize).
[[nodiscard]] std::uint32_t aggregateCoarseLevelByStrength(const RigidPlateMultigridLevel& fineLevel,
                                                           double strengthThreshold, std::uint32_t maximumAggregateSize,
                                                           RigidPlateMultigridWorkspace& workspace,
                                                           std::vector<std::uint32_t>& parentByAggregateOut);

} // namespace derivean::simulation::columnFracture::detail
