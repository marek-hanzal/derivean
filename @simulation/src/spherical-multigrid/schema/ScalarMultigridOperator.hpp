#pragma once

#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Non-owning view of an SPD scalar CSR matrix where off-diagonals are stored as positive conductances:
// (A * x)_i = diagonalEntries[i] * x_i - conductanceScale * sum_{slot} neighborConductances[slot] * x_{neighbor}.
struct ScalarMatrixView {
    std::size_t cellCount = 0U;
    std::uint32_t columnCount = 0U;
    double conductanceScale = 1.0;
    std::span<const double> diagonalEntries;
    std::span<const std::size_t> rowOffsets;
    std::span<const std::uint32_t> neighborCells;
    std::span<const double> neighborConductances;
};

struct ScalarMultigridLevel {
    std::size_t cellCount = 0U;
    std::uint32_t columnCount = 0U;
    std::vector<double> diagonalEntries;
    std::vector<double> inverseDiagonalEntries;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::size_t> lowerTriangleEnds;
    std::vector<std::uint32_t> neighborCells;
    std::vector<double> neighborConductances;
};

struct ScalarMultigridHierarchy {
    std::shared_ptr<const SphericalGridHierarchy> geometry;
    std::uint32_t coarseCycleCount = 2U; // 1 = V-cycle, 2 = W-cycle (O(N) work for 4:1 spherical coarsening).
    // Precomputed finest-level smoother helpers (avoids duplicating the finest CSR arrays).
    std::vector<double> finestInverseDiagonalEntries;
    std::vector<std::size_t> finestLowerTriangleEnds;
    // Coarse Galerkin levels indexed 0 .. (finestSubdivisionLevel - 2), where index 0 is coarsest L=1.
    std::vector<ScalarMultigridLevel> coarseLevels;
    DenseCholeskyFactor coarsestCholesky;
    bool hasCoarsestCholesky = false;
};

struct ScalarMultigridWorkspace {
    // Scratch vectors per coarse level 0 .. coarseLevels.size() - 1.
    std::vector<std::vector<double>> coarseRightHandSides;
    std::vector<std::vector<double>> coarseSolutions;
    std::vector<std::vector<double>> coarseResiduals;
    std::vector<double> finestResidual;
    // Dedicated finest fused buffer kept separate from smootherScratch so coarse L5+ Jacobi cannot overwrite it.
    std::vector<double> finestFusedSolution;
    std::vector<double> smootherScratch;
    std::vector<double> chunkDotSums;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(finestResidual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(finestFusedSolution, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(smootherScratch, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(finestResidual);
        scratchMemory::returnPooledVector(finestFusedSolution);
        scratchMemory::returnPooledVector(smootherScratch);
    }
};

} // namespace derivean::simulation::sphericalMultigrid
