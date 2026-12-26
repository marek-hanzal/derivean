#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnFracture {

// Pre-cached inter-aggregate boundary edge lever arms and target CSR slot for O(boundaryEdges) in-place Galerkin
// refreshes without re-scanning interior edges, 160-byte VoronoiSphereEdge records, or CSR neighbor lists.
struct RigidPlateBoundaryEdge {
    std::uint32_t edgeIndex = 0U;
    std::uint32_t offDiagonalSlot = 0U;
    core::Vector3Double selfLever{};
    core::Vector3Double neighborLever{};
};

} // namespace derivean::simulation::columnFracture
