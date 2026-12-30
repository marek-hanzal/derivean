#pragma once

#include "column-fracture/schema/CompactCoarseTangentFrame.hpp"
#include "column-fracture/schema/StaticTangentMembraneLink.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

// Immutable 2D-tangent stencils and compressed-sparse-row topology cached once per VoronoiSphereGrid.
struct CompactMembraneGeometry {
    std::vector<StaticTangentMembraneLink> staticLinks; // size = cellCount * 6
    std::vector<std::uint32_t> neighborIndices;         // size = cellCount * 6 (slot 5 padded to self on pentagons)
    std::vector<std::array<std::uint32_t, 2U>>
        edgeCellPairs; // compact 8 B/edge endpoints for L2-resident BFS/coarse build
    std::vector<CompactCoarseTangentFrame>
        coarseTangentFrames; // compact 24 B/cell interleaved east/north for Z_f & Z_f^T
    // Immutable precomputed 3D lever vectors (r_i x t_ij) for 3-DOF rigid-plate AMG Galerkin assembly (cellCount * 6).
    std::vector<core::Vector3Double> selfEdgeLevers;
    std::vector<core::Vector3Double> neighborEdgeLevers;
    // Immutable CSR topology for spherical 2x2 tangent-block multigrid preconditioning (built once per grid).
    std::vector<std::size_t> csrRowOffsets;
    std::vector<std::uint32_t> csrNeighborCells;
};

} // namespace derivean::simulation::columnFracture
