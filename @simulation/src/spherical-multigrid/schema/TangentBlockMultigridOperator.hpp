#pragma once

#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Row-major 2x2 block {entry00, entry01, entry10, entry11} operating on tangent vector {east, north}.
using Block2x2 = std::array<double, 4>;
using Block2x2Float = std::array<float, 4>;

// Non-owning view of an SPD 2x2-block CSR matrix on a spherical Voronoi surface grid:
// (A * v)_i = diagonalBlocks[i] * v_i + sum_{slot} offDiagonalBlocks[slot] * v_{neighbor}.
struct TangentBlockMatrixView {
    std::uint32_t cellCount = 0U;
    std::span<const Block2x2> diagonalBlocks;
    std::span<const std::size_t> rowOffsets;
    std::span<const std::uint32_t> neighborCells;
    std::span<const Block2x2> offDiagonalBlocks;
};

struct TangentBlockMultigridLevel {
    std::uint32_t cellCount = 0U;
    std::vector<Block2x2> diagonalBlocks;
    std::vector<Block2x2> inverseDiagonalBlocks;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<Block2x2> offDiagonalBlocks;
};

// Compact power-of-two-scaled single-precision 2x2-block CSR matrix for the SPD multigrid preconditioner
// (halves DRAM bandwidth vs double while outer PCG A*p, residuals, and inner products remain exact double).
struct ScaledFloatTangentBlockMatrix {
    std::uint32_t cellCount = 0U;
    std::vector<Block2x2Float> diagonalBlocks;
    std::vector<Block2x2Float> inverseDiagonalBlocks;
    std::vector<std::uint32_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<Block2x2Float> offDiagonalBlocks;
};

struct TangentBlockMultigridHierarchy {
    std::shared_ptr<const SphericalGridHierarchy> geometry;
    std::uint32_t coarseCycleCount = 2U; // 1 = V-cycle, 2 = W-cycle
    float smootherDampingFactor = 0.55F; // 0.55F for 3-node FEM (rho <= 3); 0.78F for Voronoi membrane (rho <= 2)
    double matrixScale = 1.0;            // Exact power-of-two s such that A_double = s * A_float
    double inverseMatrixScale = 1.0;     // Exact 1.0 / s
    ScaledFloatTangentBlockMatrix finestLevel;
    std::vector<ScaledFloatTangentBlockMatrix> coarseLevels;
    DenseCholeskyFactor coarsestCholesky;
    bool hasCoarsestCholesky = false;
};

// Reusable build scratch caching static coarse-level CSR topologies and direct fine-entry -> coarse-entry slot maps
// for zero-allocation in-place Galerkin hierarchy rebuilds across Picard passes.
struct TangentBlockMultigridBuildScratch {
    std::uint32_t cachedSubdivisionLevel = 0U;
    std::uint32_t cachedFinestCellCount = 0U;
    std::size_t cachedFinestEntryCount = 0U;
    std::vector<Block2x2> finestInverseDiagonalBlocks;
    std::vector<double> chunkMaximumDiagonals;
    std::vector<TangentBlockMultigridLevel> doubleCoarseLevels;
    // Per coarse level: maps each fine CSR off-diagonal entry to either diagonal (0xFFFFFFFF) or coarse off-diagonal
    // flat index, bypassing rowBuffer linear scans and sorting on every subsequent Picard rebuild.
    std::vector<std::vector<std::uint32_t>> fineSlotToCoarseEntryByLevel;
    std::vector<double> coarsestLowerTriangle;
};

struct TangentBlockMultigridWorkspace {
    std::vector<std::vector<float>> coarseRightHandSides;
    std::vector<std::vector<float>> coarseSolutions;
    std::vector<std::vector<float>> coarseResiduals;
    std::vector<float> finestRightHandSide;
    std::vector<float> finestSolution;
    std::vector<float> finestResidual;
    std::vector<float> smootherScratch;
    std::vector<double> scaleChunkMaxima;
    std::vector<double> coarsestRightHandSideDouble;
    std::vector<double> coarsestSolutionDouble;
};

} // namespace derivean::simulation::sphericalMultigrid
