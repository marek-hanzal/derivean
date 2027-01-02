#pragma once

#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {

inline constexpr std::size_t sparseVoronoiMaximumNeighbors = 6U;

// Compact 72-byte neighbor-stencil payload kept contiguous per cell so random-index multigrid coarsening, restriction,
// and Gauss-Seidel sweeps incur 1-2 cache-line reads per cell instead of 12 scattered SoA misses, while hot scalar
// fields (diagonalWeights, neighborCounts, rightHandSide) live in dedicated 64-byte-aligned SoA arrays for 11x-88x
// less bandwidth on diagonal refreshes, Newton updates, and prolongation. Unused slots [neighborCounts[i], 6) are
// zero-padded so SpMV loops stay branchless.
struct SparseVoronoiOffDiagonalRow {
    std::array<double, sparseVoronoiMaximumNeighbors> offDiagonalWeights{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    std::array<std::uint32_t, sparseVoronoiMaximumNeighbors> neighborCellIndices{0U, 0U, 0U, 0U, 0U, 0U};
};

// Hot-cold split 64-byte-aligned sparse linear system A * x = b on a VoronoiSphereGrid (screened Helmholtz, Stommel
// vorticity, lateral thermal advection-diffusion, and atmospheric moisture advection-diffusion).
struct SparseVoronoiLinearSystem {
    std::size_t cellCount = 0U;
    scratchMemory::CacheLineAlignedVector<double> diagonalWeights;
    scratchMemory::CacheLineAlignedVector<std::uint8_t> neighborCounts;
    scratchMemory::CacheLineAlignedVector<SparseVoronoiOffDiagonalRow> offDiagonalRows;
    scratchMemory::CacheLineAlignedVector<double> rightHandSide;

    void resize(std::size_t newCellCount) {
        cellCount = newCellCount;
        diagonalWeights.resize(newCellCount);
        neighborCounts.resize(newCellCount);
        offDiagonalRows.resize(newCellCount);
        rightHandSide.resize(newCellCount);
    }

    void assignIdentity(std::size_t newCellCount) {
        cellCount = newCellCount;
        diagonalWeights.assign(newCellCount, 1.0);
        neighborCounts.assign(newCellCount, 0U);
        offDiagonalRows.assign(newCellCount, SparseVoronoiOffDiagonalRow{});
        rightHandSide.assign(newCellCount, 0.0);
    }

    void clearInactiveRow(std::size_t cellIndex) noexcept {
        diagonalWeights[cellIndex] = 1.0;
        neighborCounts[cellIndex] = 0U;
        offDiagonalRows[cellIndex] = SparseVoronoiOffDiagonalRow{};
        rightHandSide[cellIndex] = 0.0;
    }

    void padUnusedNeighborSlots(std::size_t cellIndex, std::uint8_t activeSlotCount) noexcept {
        auto& row = offDiagonalRows[cellIndex];
        for (std::uint8_t slot = activeSlotCount; slot < sparseVoronoiMaximumNeighbors; ++slot) {
            row.neighborCellIndices[slot] = 0U;
            row.offDiagonalWeights[slot] = 0.0;
        }
    }
};

// Reusable 64-byte-aligned scratch workspace eliminating repeated heap allocations across sequential climate PDE
// solves.
struct SparseVoronoiSolverWorkspace {
    scratchMemory::CacheLineAlignedVector<double> inverseDiagonal;
    scratchMemory::CacheLineAlignedVector<double> residual;
    scratchMemory::CacheLineAlignedVector<double> shadowResidual;
    scratchMemory::CacheLineAlignedVector<double> searchDirection;
    scratchMemory::CacheLineAlignedVector<double> preconditionedDirection;
    scratchMemory::CacheLineAlignedVector<double> matrixTimesDirection;
    scratchMemory::CacheLineAlignedVector<double> intermediateResidual;
    scratchMemory::CacheLineAlignedVector<double> preconditionedIntermediate;
    scratchMemory::CacheLineAlignedVector<double> matrixTimesIntermediate;
    std::vector<double> jacobiScratch;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(inverseDiagonal, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(residual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(shadowResidual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(searchDirection, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(preconditionedDirection, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(matrixTimesDirection, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(intermediateResidual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(preconditionedIntermediate, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(matrixTimesIntermediate, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(jacobiScratch, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(inverseDiagonal);
        scratchMemory::returnPooledVector(residual);
        scratchMemory::returnPooledVector(shadowResidual);
        scratchMemory::returnPooledVector(searchDirection);
        scratchMemory::returnPooledVector(preconditionedDirection);
        scratchMemory::returnPooledVector(matrixTimesDirection);
        scratchMemory::returnPooledVector(intermediateResidual);
        scratchMemory::returnPooledVector(preconditionedIntermediate);
        scratchMemory::returnPooledVector(matrixTimesIntermediate);
        scratchMemory::returnPooledVector(jacobiScratch);
    }
};

// Convergence diagnostics returned by solveSparseVoronoiLinearSystem.
struct SparseVoronoiSolveResult {
    std::uint32_t iterations = 0U;
    double initialResidualNorm = 0.0;
    double finalResidualNorm = 0.0;
    double relativeResidual = 0.0;
    bool converged = false;
};

} // namespace derivean::simulation::columnClimate
