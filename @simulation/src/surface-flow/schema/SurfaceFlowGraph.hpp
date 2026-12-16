#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::surfaceFlow {

// Undirected finite-volume face joining firstCellIndex -> secondCellIndex (positive discharge orientation).
struct SurfaceFlowEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
};

// Abstract cell-and-edge graph shared by both the global Voronoi sphere and local 3D surface patches.
// Precomputed compressed-row adjacency (cellEdgeOffsets, cellEdgeIndices, cellEdgeSigns) enables
// allocation-free parallel SpMV and paired flux assembly.
struct SurfaceFlowGraph {
    std::vector<double> cellAreasSquareMeters;
    std::vector<SurfaceFlowEdge> edges;
    std::vector<std::uint32_t> cellEdgeOffsets;
    std::vector<std::uint32_t> cellEdgeIndices;
    std::vector<std::int8_t> cellEdgeSigns;
    std::uint32_t sphericalSubdivisionLevel = 0U;
};

} // namespace derivean::simulation::surfaceFlow
