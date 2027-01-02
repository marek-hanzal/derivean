#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::surfaceFlow {

// Validates cell areas and edge topology and builds compressed-row cell-to-edge adjacency lists
// so matrix-vector products and paired volume updates run without per-step graph reconstruction.
[[nodiscard]] std::expected<void, std::string> buildSurfaceFlowAdjacency(SurfaceFlowGraph& graph);

// Validates that an existing graph already carries consistent compressed-row adjacency tables.
[[nodiscard]] std::expected<void, std::string> validateSurfaceFlowGraph(const SurfaceFlowGraph& graph);

// Constructs a deterministic regular Cartesian 2D cell-and-edge graph with prebuilt CSR adjacency.
// Used identically by local 3D active surface-flow patches and Cartesian verification tests.
[[nodiscard]] std::expected<SurfaceFlowGraph, std::string> buildRegularGridSurfaceFlowGraph(std::uint32_t widthCells,
                                                                                            std::uint32_t heightCells,
                                                                                            double cellSpacingMeters);

// Constructs a spherical Voronoi finite-volume graph with prebuilt CSR adjacency and populated subdivision level.
[[nodiscard]] std::expected<SurfaceFlowGraph, std::string> buildVoronoiSphereSurfaceFlowGraph(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

} // namespace derivean::simulation::surfaceFlow
