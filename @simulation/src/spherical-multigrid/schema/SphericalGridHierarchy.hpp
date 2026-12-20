#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Geometric prolongation/restriction transfer from coarse Voronoi level (L - 1) to fine level L.
struct SphericalHierarchyTransfer {
    std::uint32_t coarseCellCount = 0U;
    std::uint32_t fineCellCount = 0U;
    // Nearest coarse Voronoi cell index for 4:1 geometric aggregation.
    std::vector<std::uint32_t> parentCoarseCellByFineCell;
    // Precomputed CSR grouping of fine cells under each coarse parent cell for O(1) parallel coarsening & restriction.
    std::vector<std::uint32_t> fineChildrenOffsetsByCoarseCell;
    std::vector<std::uint32_t> fineChildrenByCoarseCell;
    // Dual Delaunay barycentric interpolation stencil on level (L - 1) for smooth field transfers.
    std::vector<std::array<std::uint32_t, 3>> barycentricCoarseCells;
    std::vector<std::array<double, 3>> barycentricWeights;
    // Exact minimal-rotation SO(2) tangent parallel-transport matrix R_{fine <- coarse} in row-major 2x2 layout.
    std::vector<std::array<double, 4>> coarseToFineTangentRotations;
    // Compact single-precision copy of R_{fine <- coarse} (16 B/cell) for float32 multigrid restriction & prolongation.
    std::vector<std::array<float, 4>> coarseToFineTangentRotationsFloat;
};

// Immutable cached spherical Voronoi grid hierarchy spanning subdivision levels 1 .. finestSubdivisionLevel.
struct SphericalGridHierarchy {
    std::uint32_t finestSubdivisionLevel = 0U;
    // gridsByLevel[k] holds the unit-sphere Voronoi grid at subdivision level (k + 1).
    std::vector<std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid>> gridsByLevel;
    // transfersToCoarser[k] maps level (k + 2) -> level (k + 1) for k in [0, finestSubdivisionLevel - 2].
    std::vector<SphericalHierarchyTransfer> transfersToCoarser;
};

// Direct geometric coupling between a 3D mantle Voronoi level and a finer 2D crustal surface Voronoi level.
struct MantleToSurfaceGridMapping {
    std::uint32_t mantleSubdivisionLevel = 0U;
    std::uint32_t surfaceSubdivisionLevel = 0U;
    std::uint32_t mantleColumnCount = 0U;
    std::uint32_t surfaceCellCount = 0U;
    std::vector<std::uint32_t> parentMantleColumnBySurfaceCell;
    std::vector<std::array<std::uint32_t, 3>> barycentricMantleColumns;
    std::vector<std::array<double, 3>> barycentricMantleWeights;
    std::vector<std::uint32_t> surfaceChildrenOffsetsByMantleColumn;
    std::vector<std::uint32_t> surfaceChildrenByMantleColumn;
    // Transposed dual-Delaunay barycentric hat support CSR for smooth C0 conservative mantle -> surface volume remap:
    // for each mantle column c, barycentricHatSolidAnglesByMantleColumn[c] = sum_{i in support(c)} w_{i,c} * Omega_i,
    // so distributing volume V_c with delta_h_i = w_{i,c} * (V_c / (R^2 * hatSolidAngle_c)) conserves sum(delta_h_i *
    // A_i)
    // == V_c identically without discrete coarse-cell polygon seams.
    std::vector<std::uint32_t> barycentricSupportOffsetsByMantleColumn;
    std::vector<std::uint32_t> barycentricSupportCellsByMantleColumn;
    std::vector<double> barycentricSupportWeightsByMantleColumn;
    std::vector<double> barycentricHatSolidAnglesByMantleColumn;
    // Sinkhorn (1964) doubly-stochastic non-negative weights on the same 3-corner Delaunay stencil & support CSR:
    //   1. sum_c w_tilde(s, c) == 1.0 for every fine surface cell s (exact local & global mass conservation < 1e-13),
    //   2. sum_{s in support(c)} w_tilde(s, c) * Omega_surface(s) == Omega_mantle(c) for every coarse column c
    //      (exact constant-field preservation in both L_surface -> L_mantle sync and L_mantle -> L_surface deposition).
    std::vector<std::array<double, 3>> areaPreservingMantleWeights;
    std::vector<double> areaPreservingSupportWeightsByMantleColumn;
    std::vector<double> areaPreservingSolidAnglesByMantleColumn;
};

} // namespace derivean::simulation::sphericalMultigrid
