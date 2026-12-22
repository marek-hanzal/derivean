#pragma once

#include "column-fracture/schema/RigidPlateCoarseSpace.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture {

// Deterministically identifies strong intra-plate connections, extracts connected plate clusters via ascending-index
// breadth-first search, optionally bisects oversized plates, and writes selected coarse plate indices per cell.
[[nodiscard]] std::uint32_t partitionRigidPlateClusters(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
    std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace, bool bisectOversizedPlates,
    std::uint32_t plateCountCap, core::WorkQueue* workQueue, bool skipWhenSinglePlate,
    std::span<const std::uint32_t> compactNeighborIndices,
    std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs);

} // namespace derivean::simulation::columnFracture
