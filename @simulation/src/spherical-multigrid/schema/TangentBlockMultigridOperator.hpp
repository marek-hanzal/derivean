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

struct TangentBlockMultigridHierarchy {
    std::shared_ptr<const SphericalGridHierarchy> geometry;
    std::uint32_t coarseCycleCount = 2U; // 1 = V-cycle, 2 = W-cycle
    std::vector<Block2x2> finestInverseDiagonalBlocks;
    std::vector<TangentBlockMultigridLevel> coarseLevels;
    DenseCholeskyFactor coarsestCholesky;
    bool hasCoarsestCholesky = false;
};

struct TangentBlockMultigridWorkspace {
    std::vector<std::vector<double>> coarseRightHandSides;
    std::vector<std::vector<double>> coarseSolutions;
    std::vector<std::vector<double>> coarseResiduals;
    std::vector<double> finestResidual;
    std::vector<double> smootherScratch;
};

} // namespace derivean::simulation::sphericalMultigrid
