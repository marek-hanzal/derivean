#include "spherical-multigrid/fn/ScreenedHelmholtzInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {
namespace {

struct CachedScalarHelmholtzMultigrid {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t lloydRelaxationIterations = 0U;
    std::uint32_t cellCount = 0U;
    double planetRadiusMeters = 0.0;
    double smoothingLengthMeters = 0.0;
    std::vector<double> diagonalEntries;
    std::vector<double> chunkRightHandSideNormSums;
    std::vector<std::uint8_t> chunkDiagonalMatches;
    ScalarConjugateGradientWorkspace workspace;
};

[[nodiscard]] bool matchesCachedHelmholtzMetadata(const CachedScalarHelmholtzMultigrid& cache,
                                                  const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  std::uint32_t cellCount, double smoothingLengthMeters) noexcept {
    return cache.subdivisionLevel == grid.subdivisionLevel &&
           cache.lloydRelaxationIterations == grid.lloydRelaxationIterations && cache.cellCount == cellCount &&
           cache.planetRadiusMeters == grid.planetRadiusMeters &&
           cache.smoothingLengthMeters == smoothingLengthMeters && cache.diagonalEntries.size() == cellCount &&
           cache.workspace.multigridHierarchy.has_value();
}

struct ScalarHelmholtzMultigridCacheBank {
    static constexpr std::size_t slotCount = 3U;
    std::array<CachedScalarHelmholtzMultigrid, slotCount> slots{};
    std::array<std::uint64_t, slotCount> slotLastUsedSequence{};
    std::uint64_t accessSequenceCounter = 0U;
};

[[nodiscard]] std::pair<CachedScalarHelmholtzMultigrid&, bool> selectMultigridCacheSlot(
    ScalarHelmholtzMultigridCacheBank& cacheBank, const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::uint32_t cellCount, double smoothingLengthMeters) noexcept {
    std::size_t selectedSlot = ScalarHelmholtzMultigridCacheBank::slotCount;
    for (std::size_t slot = 0U; slot < ScalarHelmholtzMultigridCacheBank::slotCount; ++slot) {
        if (matchesCachedHelmholtzMetadata(cacheBank.slots[slot], grid, cellCount, smoothingLengthMeters)) {
            selectedSlot = slot;
            break;
        }
    }
    const bool metadataMatches = (selectedSlot < ScalarHelmholtzMultigridCacheBank::slotCount);
    if (!metadataMatches) {
        selectedSlot = 0U;
        for (std::size_t slot = 1U; slot < ScalarHelmholtzMultigridCacheBank::slotCount; ++slot) {
            if (cacheBank.slotLastUsedSequence[slot] < cacheBank.slotLastUsedSequence[selectedSlot]) {
                selectedSlot = slot;
            }
        }
    }
    cacheBank.slotLastUsedSequence[selectedSlot] = ++cacheBank.accessSequenceCounter;
    return {cacheBank.slots[selectedSlot], metadataMatches};
}

[[nodiscard]] std::uint32_t solveCachedScalarMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CompactScalarLaplacianGeometry& geometry,
    std::span<const double> cellMassWeightsSquareMeters, std::span<const double> weightedRightHandSide,
    double smoothingLengthMeters, double lengthSquared, double relativeTolerance, double rightHandSideNormSquared,
    bool operatorMatches, bool useWarmStart, CachedScalarHelmholtzMultigrid& multigridCache,
    std::vector<double>& solution, core::WorkQueue* workQueue) {
    if (!operatorMatches) {
        multigridCache.cellCount = 0U;
    }
    if (!(rightHandSideNormSquared > 1.0e-30)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        return 0U;
    }

    const std::uint32_t cellCount = grid.totalCellCount;
    const ScalarMatrixView matrixView{
        .cellCount = cellCount,
        .columnCount = cellCount,
        .conductanceScale = lengthSquared,
        .diagonalEntries = multigridCache.diagonalEntries,
        .rowOffsets = geometry.csrRowOffsets,
        .neighborCells = geometry.csrNeighborCells,
        .neighborConductances = geometry.csrNeighborConductances,
    };
    if (!operatorMatches) {
        if (grid.subdivisionLevel >= 2U) {
            if (!multigridCache.workspace.multigridHierarchy.has_value()) {
                multigridCache.workspace.multigridHierarchy.emplace();
            }
            rebuildGeometricScalarHelmholtzHierarchyInto(matrixView, grid.subdivisionLevel, lengthSquared,
                                                         cellMassWeightsSquareMeters,
                                                         *multigridCache.workspace.multigridHierarchy, workQueue);
        } else {
            multigridCache.workspace.multigridHierarchy.reset();
        }
    }
    const std::uint32_t iterations = solveScalarMultigridConjugateGradient(
        matrixView, grid.subdivisionLevel, weightedRightHandSide, solution, relativeTolerance,
        maximumHelmholtzSolverIterations, false, multigridCache.workspace, workQueue, !useWarmStart, false);
    if (!operatorMatches) {
        if (multigridCache.workspace.multigridHierarchy.has_value()) {
            multigridCache.subdivisionLevel = grid.subdivisionLevel;
            multigridCache.lloydRelaxationIterations = grid.lloydRelaxationIterations;
            multigridCache.cellCount = cellCount;
            multigridCache.planetRadiusMeters = grid.planetRadiusMeters;
            multigridCache.smoothingLengthMeters = smoothingLengthMeters;
        } else {
            multigridCache.cellCount = 0U;
        }
    }
    return iterations;
}

} // namespace

std::uint32_t solveAreaWeightedHelmholtzMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  const CompactScalarLaplacianGeometry& geometry,
                                                  double smoothingLengthMeters, double lengthSquared,
                                                  double relativeTolerance, std::span<const double> rightHandSide,
                                                  std::vector<double>& solution, bool useWarmStart,
                                                  core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* cells = geometry.cells.data();
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);

    // 3-slot LRU cached spherical geometric multigrid V-cycle PCG solver so mantle l_conv, flexure l_0, and
    // regional wind thermal smoothing (1,800 km) never evict each other.
    thread_local scratchMemory::ManagedThreadLocalScratch<ScalarHelmholtzMultigridCacheBank> cacheBankScratch{};
    auto [multigridCache, operatorMatches] =
        selectMultigridCacheSlot(cacheBankScratch.get(), grid, cellCount, smoothingLengthMeters);

    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);
    auto& diagonalEntries = multigridCache.diagonalEntries;
    scratchMemory::ScopedPooledVector<double> weightedRightHandSideScratch(cellCount);
    auto& weightedRightHandSide = weightedRightHandSideScratch.get();
    auto& chunkRightHandSideNormSums = multigridCache.chunkRightHandSideNormSums;
    weightedRightHandSide.resize(cellCount);
    chunkRightHandSideNormSums.resize(chunkCount);
    if (!operatorMatches) {
        diagonalEntries.resize(cellCount);
    }
    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRightHandSideNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double weightedValue = cell.cellAreaSquareMeters * rightHandSide[cellIndex];
                weightedRightHandSide[cellIndex] = weightedValue;
                world::accumulate(localRightHandSideNorm, weightedValue * weightedValue);
                if (!operatorMatches) {
                    diagonalEntries[cellIndex] = cell.cellAreaSquareMeters + lengthSquared * cell.geometricDiagonalSum;
                }
            }
            chunkRightHandSideNormSums[chunkIndex] = world::combined(localRightHandSideNorm);
        });
    const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkRightHandSideNormSums);

    return solveCachedScalarMultigrid(grid, geometry, grid.cellAreasSquareMeters, weightedRightHandSide,
                                      smoothingLengthMeters, lengthSquared, relativeTolerance, rightHandSideNormSquared,
                                      operatorMatches, useWarmStart, multigridCache, solution, workQueue);
}

std::uint32_t solveMassWeightedHelmholtzMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  const CompactScalarLaplacianGeometry& geometry,
                                                  std::span<const double> cellMassWeightsSquareMeters,
                                                  double smoothingLengthMeters, double lengthSquared,
                                                  double relativeTolerance, std::span<const double> rightHandSide,
                                                  std::vector<double>& solution, bool useWarmStart,
                                                  core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* cells = geometry.cells.data();
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);

    // 3-slot LRU cache prevents back-to-back mantle boundary-layer exchange and lateral eddy diffusion solves
    // (which use distinct smoothing length scales) from thrashing a single cache slot every substep.
    thread_local scratchMemory::ManagedThreadLocalScratch<ScalarHelmholtzMultigridCacheBank>
        diffusionCacheBankScratch{};
    auto [diffusionMultigridCache, metadataMatches] =
        selectMultigridCacheSlot(diffusionCacheBankScratch.get(), grid, cellCount, smoothingLengthMeters);

    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);
    auto& diagonalEntries = diffusionMultigridCache.diagonalEntries;
    scratchMemory::ScopedPooledVector<double> candidateDiagonalEntriesScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> weightedRightHandSideScratch(cellCount);
    auto& candidateDiagonalEntries = candidateDiagonalEntriesScratch.get();
    auto& weightedRightHandSide = weightedRightHandSideScratch.get();
    auto& chunkRightHandSideNormSums = diffusionMultigridCache.chunkRightHandSideNormSums;
    auto& chunkDiagonalMatches = diffusionMultigridCache.chunkDiagonalMatches;
    candidateDiagonalEntries.resize(cellCount);
    weightedRightHandSide.resize(cellCount);
    chunkRightHandSideNormSums.resize(chunkCount);
    chunkDiagonalMatches.resize(chunkCount);

    const double* weights = cellMassWeightsSquareMeters.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRightHandSideNorm{};
            std::uint8_t localDiagonalMatches = 1U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double cellWeight = weights[cellIndex];
                const double weightedValue = cellWeight * rightHandSide[cellIndex];
                weightedRightHandSide[cellIndex] = weightedValue;
                world::accumulate(localRightHandSideNorm, weightedValue * weightedValue);
                const double diagonalEntry = cellWeight + lengthSquared * cell.geometricDiagonalSum;
                candidateDiagonalEntries[cellIndex] = diagonalEntry;
                if (metadataMatches && diagonalEntries[cellIndex] != diagonalEntry) {
                    localDiagonalMatches = 0U;
                }
            }
            chunkRightHandSideNormSums[chunkIndex] = world::combined(localRightHandSideNorm);
            chunkDiagonalMatches[chunkIndex] = localDiagonalMatches;
        });
    const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkRightHandSideNormSums);

    bool operatorMatches = metadataMatches;
    if (operatorMatches) {
        for (const std::uint8_t matchFlag : chunkDiagonalMatches) {
            if (matchFlag == 0U) {
                operatorMatches = false;
                break;
            }
        }
    }
    if (!operatorMatches) {
        diagonalEntries.assign(candidateDiagonalEntries.begin(), candidateDiagonalEntries.end());
    }

    return solveCachedScalarMultigrid(grid, geometry, cellMassWeightsSquareMeters, weightedRightHandSide,
                                      smoothingLengthMeters, lengthSquared, relativeTolerance, rightHandSideNormSquared,
                                      operatorMatches, useWarmStart, diffusionMultigridCache, solution, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid::detail
