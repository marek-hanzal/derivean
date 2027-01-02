#include "surface-flow/fn/SurfaceFlowAlgebraicMultigrid.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowAlgebraicMultigridInternal.hpp"
#include "surface-flow/fn/SurfaceFlowCompressedMatrix.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double compensatedDotProduct(std::span<const double> firstVector, std::span<const double> secondVector,
                                           std::vector<double>& chunkPartials, core::WorkQueue* workQueue) {
    const std::size_t count = firstVector.size();
    const std::size_t chunkCount = (count + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    chunkPartials.resize(chunkCount);
    dispatchSurfaceFlowChunks(count, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, count);
        world::CompensatedSum localDot{};
        for (std::size_t index = begin; index < end; ++index) {
            world::accumulate(localDot, firstVector[index] * secondVector[index]);
        }
        chunkPartials[chunkIndex] = world::combined(localDot);
    });
    return detail::sumSurfaceFlowChunkPartials(chunkPartials);
}

} // namespace

std::expected<std::uint32_t, std::string> solveStiffSurfaceFlowWithAlgebraicMultigrid(
    std::span<const double> diagonalEntriesSquareMeters, std::span<const std::size_t> compressedRowOffsets,
    std::span<const std::uint32_t> compressedNeighborCells, std::span<const double> compressedNeighborWeights,
    std::span<const double> rightHandSideCubicMeters, double relativeTolerance, std::uint32_t maximumIterations,
    std::span<double> deltaDepthOutMeters, std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::size_t cellCount = diagonalEntriesSquareMeters.size();
    std::vector<std::uint32_t> fullToActive(cellCount, detail::unassignedAggregateIndex);
    std::vector<std::uint32_t> activeToFull;
    activeToFull.reserve(cellCount);
    for (std::size_t cell = 0U; cell < cellCount; ++cell) {
        bool hasPositiveCoupling = false;
        for (std::size_t slot = compressedRowOffsets[cell]; slot < compressedRowOffsets[cell + 1U]; ++slot) {
            if (compressedNeighborWeights[slot] > 0.0) {
                hasPositiveCoupling = true;
                break;
            }
        }
        if (hasPositiveCoupling) {
            fullToActive[cell] = static_cast<std::uint32_t>(activeToFull.size());
            activeToFull.push_back(static_cast<std::uint32_t>(cell));
        } else {
            deltaDepthOutMeters[cell] = rightHandSideCubicMeters[cell] / diagonalEntriesSquareMeters[cell];
        }
    }

    const std::size_t activeCount = activeToFull.size();
    if (activeCount == 0U) {
        return 1U;
    }

    detail::AlgebraicMultigridLevel finestLevel{};
    finestLevel.nodeCount = activeCount;
    finestLevel.diagonalEntries.resize(activeCount);
    finestLevel.inverseDiagonalEntries.resize(activeCount);
    finestLevel.excessDiagonalEntries.resize(activeCount);
    finestLevel.rowOffsets.resize(activeCount + 1U, 0U);
    finestLevel.neighborNodes.reserve(compressedNeighborCells.size());
    finestLevel.neighborWeights.reserve(compressedNeighborWeights.size());
    std::vector<double> activeRightHandSide(activeCount, 0.0);
    for (std::size_t activeNode = 0U; activeNode < activeCount; ++activeNode) {
        const std::uint32_t fullCell = activeToFull[activeNode];
        const double diagonal = diagonalEntriesSquareMeters[fullCell];
        finestLevel.diagonalEntries[activeNode] = diagonal;
        finestLevel.inverseDiagonalEntries[activeNode] = 1.0 / diagonal;
        activeRightHandSide[activeNode] = rightHandSideCubicMeters[fullCell];
        finestLevel.rowOffsets[activeNode] = finestLevel.neighborNodes.size();
        double offDiagonalSum = 0.0;
        for (std::size_t slot = compressedRowOffsets[fullCell]; slot < compressedRowOffsets[fullCell + 1U]; ++slot) {
            const double weight = compressedNeighborWeights[slot];
            if (weight > 0.0) {
                finestLevel.neighborNodes.push_back(fullToActive[compressedNeighborCells[slot]]);
                finestLevel.neighborWeights.push_back(weight);
                offDiagonalSum += weight;
            }
        }
        finestLevel.excessDiagonalEntries[activeNode] = std::max(0.0, diagonal - offDiagonalSum);
    }
    finestLevel.rowOffsets[activeCount] = finestLevel.neighborNodes.size();

    std::vector<detail::AlgebraicMultigridLevel> levels;
    levels.reserve(detail::maximumHierarchyLevels);
    levels.push_back(std::move(finestLevel));
    detail::buildCoarseAlgebraicMultigridLevels(levels);

    std::vector<double> solution(activeCount, 0.0);
    std::vector<double> residual = activeRightHandSide;
    std::vector<double> preconditioned(activeCount, 0.0);
    std::vector<double> matrixProduct(activeCount, 0.0);
    std::vector<double> chunkPartials;
    core::WorkQueue* activeWorkQueue = (activeCount >= 8192U) ? workQueue : nullptr;

    detail::applyAlgebraicMultigridCycle(levels, 0U, residual, preconditioned);
    std::vector<double> searchDirection = preconditioned;
    const double initialResidualDot = compensatedDotProduct(residual, preconditioned, chunkPartials, activeWorkQueue);
    if (!std::isfinite(initialResidualDot) || initialResidualDot < 0.0) {
        return std::unexpected("Surface-flow AMG linear solver encountered non-finite initial residual magnitude");
    }
    if (initialResidualDot == 0.0) {
        for (std::size_t activeNode = 0U; activeNode < activeCount; ++activeNode) {
            deltaDepthOutMeters[activeToFull[activeNode]] = 0.0;
        }
        return 0U;
    }

    double residualPreconditionedDot = initialResidualDot;
    const double targetResidualDot = relativeTolerance * relativeTolerance * initialResidualDot;
    const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);
    const auto& finest = levels.front();

    for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow linear solver cancelled");
        }
        const double curvature = detail::multiplyCompressedSystemMatrixAndDot(
            finest.diagonalEntries, finest.rowOffsets, finest.neighborNodes, finest.neighborWeights, searchDirection,
            matrixProduct, &chunkPartials, activeWorkQueue);
        if (!std::isfinite(curvature) || !(curvature > 0.0)) {
            return std::unexpected("Surface-flow linear solver encountered non-positive symmetric definite curvature");
        }
        const double stepLength = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Surface-flow linear solver produced non-finite step length");
        }
        dispatchSurfaceFlowChunks(activeCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, activeCount);
            for (std::size_t node = begin; node < end; ++node) {
                solution[node] += stepLength * searchDirection[node];
                residual[node] -= stepLength * matrixProduct[node];
            }
        });
        std::ranges::fill(preconditioned, 0.0);
        detail::applyAlgebraicMultigridCycle(levels, 0U, residual, preconditioned);
        const double nextResidualDot = compensatedDotProduct(residual, preconditioned, chunkPartials, activeWorkQueue);
        if (!std::isfinite(nextResidualDot) || nextResidualDot < 0.0) {
            return std::unexpected("Surface-flow linear solver encountered invalid preconditioned residual");
        }
        if (nextResidualDot <= targetResidualDot) {
            for (std::size_t activeNode = 0U; activeNode < activeCount; ++activeNode) {
                deltaDepthOutMeters[activeToFull[activeNode]] = solution[activeNode];
            }
            return iteration + 1U;
        }
        const double directionScale = nextResidualDot / residualPreconditionedDot;
        dispatchSurfaceFlowChunks(activeCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, activeCount);
            for (std::size_t node = begin; node < end; ++node) {
                searchDirection[node] = preconditioned[node] + directionScale * searchDirection[node];
            }
        });
        residualPreconditionedDot = nextResidualDot;
    }

    const double finalRelativeResidual = std::sqrt(residualPreconditionedDot / initialResidualDot);
    if (finalRelativeResidual <= std::max(10.0 * relativeTolerance, 1.0e-5)) {
        for (std::size_t activeNode = 0U; activeNode < activeCount; ++activeNode) {
            deltaDepthOutMeters[activeToFull[activeNode]] = solution[activeNode];
        }
        return iterationLimit;
    }
    return std::unexpected(
        std::format("Surface-flow AMG PCG failed to converge within {} iterations (relative residual {:.3e})",
                    iterationLimit, finalRelativeResidual));
}

} // namespace derivean::simulation::surfaceFlow
