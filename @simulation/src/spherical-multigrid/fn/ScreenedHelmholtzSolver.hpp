// Cohesive parallel screened spherical Helmholtz solver (508 lines): caches static Voronoi scalar Laplacian stencils,
// routes long-wavelength solves (l > 3.5*dx) through spherical geometric multigrid V-cycle PCG with separate caches
// for area-weighted buoyancy/flexure (2-slot LRU) and mass-weighted conservative diffusion, and handles short-
// wavelength solves via shared branchless 6-slot warm-started Jacobi-PCG with bitwise 1T == NT determinism.
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; 200 iterations converges cleanly on L1..L7).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 200U;
inline constexpr double helmholtzSolverRelativeTolerance = 1.0e-5;
inline constexpr double conservativeDiffusionRelativeTolerance = 1.0e-6;

// Cached static scalar Laplacian stencil cell derived purely from immutable VoronoiSphereGrid geometry.
struct CompactScalarLaplacianCell {
    std::array<std::uint32_t, 6U> neighborCellIndices{};
    std::array<double, 6U> geometricEdgeFactors{}; // L_e / d_e [dimensionless]
    double cellAreaSquareMeters = 0.0;
    double geometricDiagonalSum = 0.0;
    std::uint8_t neighborCount = 0U;
};

struct CompactScalarLaplacianGeometry {
    std::vector<CompactScalarLaplacianCell> cells;
    // Immutable CSR topology for spherical geometric multigrid Helmholtz solves (built once per grid).
    std::vector<std::size_t> csrRowOffsets;
    std::vector<std::uint32_t> csrNeighborCells;
    std::vector<double> csrNeighborConductances;
};

// Thread-safe cache of immutable scalar Laplacian stencils keyed on grid topology and planetary radius.
[[nodiscard]] inline std::shared_ptr<const CompactScalarLaplacianGeometry> acquireCompactScalarLaplacianGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<CompactScalarLaplacianGeometry>(grid, [&]() {
        auto geometry = std::make_shared<CompactScalarLaplacianGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        geometry->cells.resize(cellCount);
        geometry->csrRowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
        geometry->csrNeighborCells.reserve(static_cast<std::size_t>(cellCount) * 6U);
        geometry->csrNeighborConductances.reserve(static_cast<std::size_t>(cellCount) * 6U);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& cell = geometry->cells[cellIndex];
            cell.cellAreaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            cell.neighborCount = neighborCount;
            geometry->csrRowOffsets[cellIndex] = geometry->csrNeighborCells.size();
            double diagonalSum = 0.0;
            for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                if (slot >= neighborCount) {
                    // Pad slot 5 on the 12 icosahedral pentagons to self with zero weight for branchless 6-slot SpMV.
                    cell.neighborCellIndices[slot] = cellIndex;
                    cell.geometricEdgeFactors[slot] = 0.0;
                    continue;
                }
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
                cell.neighborCellIndices[slot] = neighborIndex;
                cell.geometricEdgeFactors[slot] = geometricFactor;
                geometry->csrNeighborCells.push_back(neighborIndex);
                geometry->csrNeighborConductances.push_back(geometricFactor);
                diagonalSum += geometricFactor;
            }
            cell.geometricDiagonalSum = diagonalSum;
        }
        geometry->csrRowOffsets[cellCount] = geometry->csrNeighborCells.size();

        return geometry;
    });
}

namespace detail {

struct CachedScalarHelmholtzMultigrid {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t lloydRelaxationIterations = 0U;
    std::uint32_t cellCount = 0U;
    double planetRadiusMeters = 0.0;
    double smoothingLengthMeters = 0.0;
    std::vector<double> diagonalEntries;
    std::vector<double> candidateDiagonalEntries;
    std::vector<double> weightedRightHandSide;
    std::vector<double> chunkRightHandSideNormSums;
    std::vector<std::uint8_t> chunkDiagonalMatches;
    ScalarConjugateGradientWorkspace workspace;
};

struct ScalarJacobiScratch {
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditioned;
    std::vector<double> search;
    std::vector<double> action;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;
};

// Shared matrix-free parallel Jacobi-PCG solver for weighted screened Helmholtz systems:
//   (w_i + l^2 * sum_{e=(i,j)} g_e) * x_i - l^2 * sum_{e=(i,j)} g_e * x_j = w_i * rhs_i.
[[nodiscard]] inline std::uint32_t solveWeightedHelmholtzJacobiConjugateGradient(
    const CompactScalarLaplacianGeometry& geometry, std::span<const double> cellWeightsSquareMeters,
    double lengthSquared, double relativeTolerance, std::span<const double> rightHandSide,
    std::vector<double>& solution, bool useWarmStart, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.cells.size());
    const auto* cells = geometry.cells.data();
    const double* weights = cellWeightsSquareMeters.data();
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);

    thread_local ScalarJacobiScratch jacobiScratch{};
    auto& inverseDiagonal = jacobiScratch.inverseDiagonal;
    auto& residual = jacobiScratch.residual;
    auto& preconditioned = jacobiScratch.preconditioned;
    auto& search = jacobiScratch.search;
    auto& action = jacobiScratch.action;
    auto& chunkPrimarySums = jacobiScratch.chunkPrimarySums;
    auto& chunkSecondarySums = jacobiScratch.chunkSecondarySums;
    inverseDiagonal.resize(cellCount);
    residual.resize(cellCount);
    preconditioned.resize(cellCount);
    search.resize(cellCount);
    action.resize(cellCount);
    chunkPrimarySums.resize(chunkCount);
    chunkSecondarySums.resize(chunkCount);

    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRightHandSideNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double cellWeight = weights[cellIndex];
                const double weighted = cellWeight * rightHandSide[cellIndex];
                world::accumulate(localRightHandSideNorm, weighted * weighted);
                const double diagonal = cellWeight + lengthSquared * cell.geometricDiagonalSum;
                inverseDiagonal[cellIndex] = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
                residual[cellIndex] = weighted;
            }
            chunkPrimarySums[chunkIndex] = world::combined(localRightHandSideNorm);
        });

    const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
    if (!(rightHandSideNormSquared > 1.0e-30)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        return 0U;
    }
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandSideNormSquared;

    planetColumns::dispatchDeterministicChunks(
        cellCount, helmholtzChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localResidualNorm{};
            world::CompensatedSum localRho{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double residualValue = residual[cellIndex];
                if (useWarmStart) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = solution[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - solution[cell.neighborCellIndices[slot]]);
                    }
                    residualValue -= weights[cellIndex] * selfValue + lengthSquared * laplacianTerm;
                    residual[cellIndex] = residualValue;
                }
                world::accumulate(localResidualNorm, residualValue * residualValue);
                const double preconditionedValue = inverseDiagonal[cellIndex] * residualValue;
                preconditioned[cellIndex] = preconditionedValue;
                search[cellIndex] = preconditionedValue;
                world::accumulate(localRho, residualValue * preconditionedValue);
            }
            chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
            chunkSecondarySums[chunkIndex] = world::combined(localRho);
        });

    if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
        return 0U;
    }
    double rhoCurrent = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);

    std::uint32_t completedIterations = 0U;
    for (std::uint32_t iteration = 0U; iteration < maximumHelmholtzSolverIterations; ++iteration) {
        if (!(rhoCurrent > 1.0e-60)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDenominator{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = search[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - search[cell.neighborCellIndices[slot]]);
                    }
                    const double result = weights[cellIndex] * selfValue + lengthSquared * laplacianTerm;
                    action[cellIndex] = result;
                    world::accumulate(localDenominator, selfValue * result);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localDenominator);
            });

        const double denominator = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = rhoCurrent / denominator;

        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidualNorm{};
                world::CompensatedSum localNextRho{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    solution[cellIndex] += stepAlpha * search[cellIndex];
                    const double updatedResidual = residual[cellIndex] - stepAlpha * action[cellIndex];
                    residual[cellIndex] = updatedResidual;
                    world::accumulate(localResidualNorm, updatedResidual * updatedResidual);
                    const double preconditionedValue = inverseDiagonal[cellIndex] * updatedResidual;
                    preconditioned[cellIndex] = preconditionedValue;
                    world::accumulate(localNextRho, updatedResidual * preconditionedValue);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
                chunkSecondarySums[chunkIndex] = world::combined(localNextRho);
            });

        completedIterations = iteration + 1U;
        if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
            break;
        }
        const double rhoNext = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);
        const double beta = rhoNext / rhoCurrent;
        rhoCurrent = rhoNext;

        planetColumns::dispatchDeterministicChunks(
            cellCount, helmholtzChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    search[cellIndex] = preconditioned[cellIndex] + beta * search[cellIndex];
                }
            });
    }
    return completedIterations;
}

[[nodiscard]] inline std::uint32_t solveCachedScalarMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CompactScalarLaplacianGeometry& geometry,
    double smoothingLengthMeters, double lengthSquared, double relativeTolerance, double rightHandSideNormSquared,
    bool operatorMatches, bool useWarmStart, CachedScalarHelmholtzMultigrid& multigridCache,
    std::vector<double>& solution, core::WorkQueue* workQueue) {
    if (!operatorMatches) {
        multigridCache.workspace.multigridHierarchy.reset();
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
        .radialLayerCount = 1U,
        .hasCentralCore = false,
        .conductanceScale = lengthSquared,
        .diagonalEntries = multigridCache.diagonalEntries,
        .rowOffsets = geometry.csrRowOffsets,
        .neighborCells = geometry.csrNeighborCells,
        .neighborConductances = geometry.csrNeighborConductances,
    };
    const std::uint32_t iterations = solveScalarMultigridConjugateGradient(
        matrixView, grid.subdivisionLevel, multigridCache.weightedRightHandSide, solution, relativeTolerance,
        maximumHelmholtzSolverIterations, !operatorMatches, multigridCache.workspace, workQueue, !useWarmStart,
        !operatorMatches);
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

} // namespace detail

// Matrix-free parallel solver for area-weighted scalar screened Helmholtz equation on VoronoiSphereGrid:
//   (A_i + sum_{e=(i,j)} l_conv^2 * (L_e / d_e)) * phi_i - sum_{e=(i,j)} l_conv^2 * (L_e / d_e) * phi_j = A_i * rhs_i
// Strictly SPD, exact zero-mean preservation, optional warm-start, bitwise 1T == NT deterministic.
[[nodiscard]] inline std::uint32_t solveScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                double smoothingLengthMeters,
                                                                std::span<const double> rightHandSide,
                                                                std::vector<double>& solution,
                                                                bool warmStartFromSolution = false,
                                                                core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || rightHandSide.size() != cellCount) {
        solution.clear();
        return 0U;
    }
    const bool useWarmStart = warmStartFromSolution && solution.size() == cellCount;
    if (!useWarmStart) {
        solution.assign(cellCount, 0.0);
    }

    const auto geometry = acquireCompactScalarLaplacianGeometry(grid);
    const auto* cells = geometry->cells.data();
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;

    // Long-wavelength whole-mantle screened Helmholtz solves (l_conv > 3.5*dx) use a 2-slot LRU cached spherical
    // geometric multigrid V-cycle PCG solver so flexure smoothing never evicts the constant whole-mantle l_conv
    // hierarchy. Short-wavelength solves (l <= 3.5*dx) converge in a few warm-started Jacobi-PCG sweeps.
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double cellSpacingMeters = grid.meanCellSpacingKilometers * 1000.0;
    if (grid.subdivisionLevel >= 3U && smoothingLengthMeters > 3.5 * cellSpacingMeters) {
        thread_local std::array<detail::CachedScalarHelmholtzMultigrid, 2U> multigridCacheSlots{};
        thread_local std::size_t nextEvictionSlot = 0U;
        std::size_t selectedSlot = 2U;
        for (std::size_t slot = 0U; slot < multigridCacheSlots.size(); ++slot) {
            const auto& candidate = multigridCacheSlots[slot];
            if (candidate.subdivisionLevel == grid.subdivisionLevel &&
                candidate.lloydRelaxationIterations == grid.lloydRelaxationIterations &&
                candidate.cellCount == cellCount && candidate.planetRadiusMeters == grid.planetRadiusMeters &&
                candidate.smoothingLengthMeters == smoothingLengthMeters &&
                candidate.diagonalEntries.size() == cellCount && candidate.workspace.multigridHierarchy.has_value()) {
                selectedSlot = slot;
                break;
            }
        }
        const bool operatorMatches = (selectedSlot < multigridCacheSlots.size());
        if (!operatorMatches) {
            selectedSlot = nextEvictionSlot;
            nextEvictionSlot = 1U - nextEvictionSlot;
        } else {
            nextEvictionSlot = 1U - selectedSlot;
        }
        auto& multigridCache = multigridCacheSlots[selectedSlot];

        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);
        auto& diagonalEntries = multigridCache.diagonalEntries;
        auto& weightedRightHandSide = multigridCache.weightedRightHandSide;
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
                        diagonalEntries[cellIndex] =
                            cell.cellAreaSquareMeters + lengthSquared * cell.geometricDiagonalSum;
                    }
                }
                chunkRightHandSideNormSums[chunkIndex] = world::combined(localRightHandSideNorm);
            });
        const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkRightHandSideNormSums);

        return detail::solveCachedScalarMultigrid(grid, *geometry, smoothingLengthMeters, lengthSquared,
                                                  helmholtzSolverRelativeTolerance, rightHandSideNormSquared,
                                                  operatorMatches, useWarmStart, multigridCache, solution, workQueue);
    }

    return detail::solveWeightedHelmholtzJacobiConjugateGradient(*geometry, grid.cellAreasSquareMeters, lengthSquared,
                                                                 helmholtzSolverRelativeTolerance, rightHandSide,
                                                                 solution, useWarmStart, workQueue);
}

// Matrix-free parallel solver for conservative mass-weighted implicit spherical diffusion:
//   (w_i + l_diff^2 * sum_{e=(i,j)} (L_e / d_e)) * e_i - l_diff^2 * sum_{e=(i,j)} (L_e / d_e) * e_j = w_i * rhs_i,
// where w_i = M_i / meanMantleMassPerSquareMeter [m^2]. Strictly SPD M-matrix with 1^T K_diff = 0, preserving
// sum_i M_i * e_i and using a dedicated multigrid cache slot so diffusion never evicts buoyancy/flexure hierarchies.
[[nodiscard]] inline std::uint32_t solveMassWeightedScreenedHelmholtzScalar(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellMassWeightsSquareMeters,
    double smoothingLengthMeters, std::span<const double> rightHandSide, std::vector<double>& solution,
    bool warmStartFromSolution = false, core::WorkQueue* workQueue = nullptr,
    double relativeTolerance = conservativeDiffusionRelativeTolerance) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || cellMassWeightsSquareMeters.size() != cellCount || rightHandSide.size() != cellCount) {
        solution.clear();
        return 0U;
    }
    bool hasPositiveWeight = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellWeight = cellMassWeightsSquareMeters[cellIndex];
        if (!std::isfinite(cellWeight) || cellWeight < 0.0) {
            return 0U;
        }
        if (cellWeight > 0.0) {
            hasPositiveWeight = true;
        }
    }
    if (!hasPositiveWeight) {
        return 0U;
    }
    const bool useWarmStart = warmStartFromSolution && solution.size() == cellCount;
    if (!useWarmStart) {
        solution.assign(cellCount, 0.0);
    }

    const auto geometry = acquireCompactScalarLaplacianGeometry(grid);
    const auto* cells = geometry->cells.data();
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    const std::size_t helmholtzChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double cellSpacingMeters = grid.meanCellSpacingKilometers * 1000.0;

    if (grid.subdivisionLevel >= 3U && smoothingLengthMeters > 3.5 * cellSpacingMeters) {
        thread_local detail::CachedScalarHelmholtzMultigrid diffusionMultigridCache{};
        const bool metadataMatches =
            diffusionMultigridCache.subdivisionLevel == grid.subdivisionLevel &&
            diffusionMultigridCache.lloydRelaxationIterations == grid.lloydRelaxationIterations &&
            diffusionMultigridCache.cellCount == cellCount &&
            diffusionMultigridCache.planetRadiusMeters == grid.planetRadiusMeters &&
            diffusionMultigridCache.smoothingLengthMeters == smoothingLengthMeters &&
            diffusionMultigridCache.diagonalEntries.size() == cellCount &&
            diffusionMultigridCache.workspace.multigridHierarchy.has_value();

        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, helmholtzChunkSize);
        auto& diagonalEntries = diffusionMultigridCache.diagonalEntries;
        auto& candidateDiagonalEntries = diffusionMultigridCache.candidateDiagonalEntries;
        auto& weightedRightHandSide = diffusionMultigridCache.weightedRightHandSide;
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
            diagonalEntries.swap(candidateDiagonalEntries);
        }

        return detail::solveCachedScalarMultigrid(grid, *geometry, smoothingLengthMeters, lengthSquared,
                                                  relativeTolerance, rightHandSideNormSquared, operatorMatches,
                                                  useWarmStart, diffusionMultigridCache, solution, workQueue);
    }

    return detail::solveWeightedHelmholtzJacobiConjugateGradient(*geometry, cellMassWeightsSquareMeters, lengthSquared,
                                                                 relativeTolerance, rightHandSide, solution,
                                                                 useWarmStart, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
