// Cohesive algebraic aggregation multigrid PCG solver (~444 lines) implementing Notay (2010)
// double-pairwise strong-edge aggregation (docs/credits.md) with symmetric Gauss-Seidel smoothing
// and exact coarsest dense Cholesky solve for high-contrast wet/dry planetary surface-flow matrices.
#include "surface-flow/fn/SurfaceFlowAlgebraicMultigrid.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

constexpr std::uint32_t unassignedAggregateIndex = std::numeric_limits<std::uint32_t>::max();
constexpr double strongCouplingThreshold = 0.25;
constexpr double diagonalDominanceSingletonRatio = 1.0e4;
constexpr std::size_t coarsestTargetNodeCount = 128U;
constexpr std::size_t maximumDenseCholeskyDimension = 512U;
constexpr std::size_t maximumHierarchyLevels = 10U;
constexpr std::uint32_t coarseCycleRepetitions = 2U;

struct AlgebraicMultigridLevel {
    std::size_t nodeCount = 0U;
    std::vector<double> diagonalEntries;
    std::vector<double> inverseDiagonalEntries;
    std::vector<double> excessDiagonalEntries;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborNodes;
    std::vector<double> neighborWeights;
    std::vector<std::uint32_t> aggregateByFineNode;
    std::vector<double> rightHandSide;
    std::vector<double> solution;
    sphericalMultigrid::DenseCholeskyFactor coarsestCholesky{};
    bool hasCoarsestCholesky = false;
};

struct NeighborWeightEntry {
    std::uint32_t neighborNode = 0U;
    double weight = 0.0;
};

[[nodiscard]] double compensatedDotProduct(std::span<const double> firstVector,
                                           std::span<const double> secondVector) noexcept {
    world::CompensatedSum total{};
    for (std::size_t index = 0U; index < firstVector.size(); ++index) {
        world::accumulate(total, firstVector[index] * secondVector[index]);
    }
    return world::combined(total);
}

[[nodiscard]] std::uint32_t buildPairwiseStrongAggregates(const AlgebraicMultigridLevel& level,
                                                          std::vector<std::uint32_t>& aggregateByNode) {
    const std::size_t nodeCount = level.nodeCount;
    aggregateByNode.assign(nodeCount, unassignedAggregateIndex);
    std::vector<double> maximumOffDiagonal(nodeCount, 0.0);
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        double maximumWeight = 0.0;
        for (std::size_t slot = level.rowOffsets[node]; slot < level.rowOffsets[node + 1U]; ++slot) {
            maximumWeight = std::max(maximumWeight, level.neighborWeights[slot]);
        }
        maximumOffDiagonal[node] = maximumWeight;
    }

    std::uint32_t nextAggregate = 0U;
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        if (aggregateByNode[node] != unassignedAggregateIndex) {
            continue;
        }
        if (!(maximumOffDiagonal[node] > 0.0) ||
            level.excessDiagonalEntries[node] > diagonalDominanceSingletonRatio * maximumOffDiagonal[node]) {
            aggregateByNode[node] = nextAggregate++;
            continue;
        }
        const double thresholdNode = strongCouplingThreshold * maximumOffDiagonal[node];
        std::uint32_t bestPartner = unassignedAggregateIndex;
        double bestPartnerWeight = 0.0;
        for (std::size_t slot = level.rowOffsets[node]; slot < level.rowOffsets[node + 1U]; ++slot) {
            const std::uint32_t neighbor = level.neighborNodes[slot];
            if (aggregateByNode[neighbor] != unassignedAggregateIndex) {
                continue;
            }
            const double weight = level.neighborWeights[slot];
            if ((weight >= thresholdNode || weight >= strongCouplingThreshold * maximumOffDiagonal[neighbor]) &&
                weight > bestPartnerWeight) {
                bestPartnerWeight = weight;
                bestPartner = neighbor;
            }
        }
        if (bestPartner != unassignedAggregateIndex) {
            const std::uint32_t aggregateId = nextAggregate++;
            aggregateByNode[node] = aggregateId;
            aggregateByNode[bestPartner] = aggregateId;
        } else {
            std::uint32_t bestExistingAggregate = unassignedAggregateIndex;
            double bestExistingWeight = 0.0;
            for (std::size_t slot = level.rowOffsets[node]; slot < level.rowOffsets[node + 1U]; ++slot) {
                const std::uint32_t neighbor = level.neighborNodes[slot];
                if (aggregateByNode[neighbor] == unassignedAggregateIndex) {
                    continue;
                }
                const double weight = level.neighborWeights[slot];
                if (weight >= thresholdNode && weight > bestExistingWeight) {
                    bestExistingWeight = weight;
                    bestExistingAggregate = aggregateByNode[neighbor];
                }
            }
            aggregateByNode[node] =
                (bestExistingAggregate != unassignedAggregateIndex) ? bestExistingAggregate : nextAggregate++;
        }
    }
    return nextAggregate;
}

[[nodiscard]] AlgebraicMultigridLevel buildGalerkinCoarseLevel(const AlgebraicMultigridLevel& fineLevel,
                                                               std::span<const std::uint32_t> aggregateByFineNode,
                                                               std::uint32_t coarseNodeCount) {
    AlgebraicMultigridLevel coarse{};
    coarse.nodeCount = coarseNodeCount;
    std::vector<std::uint32_t> childCounts(coarseNodeCount, 0U);
    for (std::uint32_t aggregateId : aggregateByFineNode) {
        ++childCounts[aggregateId];
    }
    std::vector<std::uint32_t> childOffsets(static_cast<std::size_t>(coarseNodeCount) + 1U, 0U);
    for (std::uint32_t aggregateId = 0U; aggregateId < coarseNodeCount; ++aggregateId) {
        childOffsets[aggregateId + 1U] = childOffsets[aggregateId] + childCounts[aggregateId];
    }
    std::vector<std::uint32_t> childNodes(fineLevel.nodeCount);
    std::vector<std::uint32_t> writeCursor = childOffsets;
    for (std::size_t fineNode = 0U; fineNode < fineLevel.nodeCount; ++fineNode) {
        childNodes[writeCursor[aggregateByFineNode[fineNode]]++] = static_cast<std::uint32_t>(fineNode);
    }

    coarse.diagonalEntries.resize(coarseNodeCount, 0.0);
    coarse.inverseDiagonalEntries.resize(coarseNodeCount, 0.0);
    coarse.excessDiagonalEntries.resize(coarseNodeCount, 0.0);
    coarse.rowOffsets.resize(static_cast<std::size_t>(coarseNodeCount) + 1U, 0U);
    coarse.neighborNodes.reserve(fineLevel.neighborNodes.size());
    coarse.neighborWeights.reserve(fineLevel.neighborWeights.size());

    std::vector<NeighborWeightEntry> rowBuffer;
    rowBuffer.reserve(32U);
    for (std::uint32_t aggregateId = 0U; aggregateId < coarseNodeCount; ++aggregateId) {
        rowBuffer.clear();
        double excessSum = 0.0;
        for (std::uint32_t childSlot = childOffsets[aggregateId]; childSlot < childOffsets[aggregateId + 1U];
             ++childSlot) {
            const std::uint32_t fineNode = childNodes[childSlot];
            excessSum += fineLevel.excessDiagonalEntries[fineNode];
            for (std::size_t slot = fineLevel.rowOffsets[fineNode]; slot < fineLevel.rowOffsets[fineNode + 1U];
                 ++slot) {
                const std::uint32_t coarseNeighbor = aggregateByFineNode[fineLevel.neighborNodes[slot]];
                if (coarseNeighbor == aggregateId) {
                    continue;
                }
                const double weight = fineLevel.neighborWeights[slot];
                bool merged = false;
                for (auto& existing : rowBuffer) {
                    if (existing.neighborNode == coarseNeighbor) {
                        existing.weight += weight;
                        merged = true;
                        break;
                    }
                }
                if (!merged) {
                    rowBuffer.push_back({coarseNeighbor, weight});
                }
            }
        }
        std::ranges::sort(rowBuffer, {}, &NeighborWeightEntry::neighborNode);
        coarse.rowOffsets[aggregateId] = coarse.neighborNodes.size();
        double offDiagonalSum = 0.0;
        for (const auto& entry : rowBuffer) {
            coarse.neighborNodes.push_back(entry.neighborNode);
            coarse.neighborWeights.push_back(entry.weight);
            offDiagonalSum += entry.weight;
        }
        coarse.excessDiagonalEntries[aggregateId] = excessSum;
        coarse.diagonalEntries[aggregateId] = excessSum + offDiagonalSum;
        coarse.inverseDiagonalEntries[aggregateId] = 1.0 / coarse.diagonalEntries[aggregateId];
    }
    coarse.rowOffsets[coarseNodeCount] = coarse.neighborNodes.size();
    return coarse;
}

void sweepGaussSeidel(const AlgebraicMultigridLevel& level, std::span<const double> rightHandSide,
                      std::span<double> solution, bool reverseOrder) noexcept {
    const std::size_t nodeCount = level.nodeCount;
    const auto* rowOffsets = level.rowOffsets.data();
    const auto* neighbors = level.neighborNodes.data();
    const auto* weights = level.neighborWeights.data();
    const auto* inverseDiagonals = level.inverseDiagonalEntries.data();
    if (!reverseOrder) {
        for (std::size_t node = 0U; node < nodeCount; ++node) {
            double sum = rightHandSide[node];
            for (std::size_t slot = rowOffsets[node]; slot < rowOffsets[node + 1U]; ++slot) {
                sum += weights[slot] * solution[neighbors[slot]];
            }
            solution[node] = inverseDiagonals[node] * sum;
        }
    } else {
        for (std::size_t node = nodeCount; node-- > 0U;) {
            double sum = rightHandSide[node];
            for (std::size_t slot = rowOffsets[node]; slot < rowOffsets[node + 1U]; ++slot) {
                sum += weights[slot] * solution[neighbors[slot]];
            }
            solution[node] = inverseDiagonals[node] * sum;
        }
    }
}

void applyMultigridCycle(std::vector<AlgebraicMultigridLevel>& levels, std::size_t levelIndex,
                         std::span<const double> rightHandSide, std::span<double> solution) {
    auto& level = levels[levelIndex];
    if (levelIndex + 1U == levels.size()) {
        if (level.hasCoarsestCholesky) {
            sphericalMultigrid::solveDenseCholesky(level.coarsestCholesky, rightHandSide, solution);
            return;
        }
        std::ranges::fill(solution, 0.0);
        for (int sweep = 0; sweep < 10; ++sweep) {
            sweepGaussSeidel(level, rightHandSide, solution, false);
        }
        for (int sweep = 0; sweep < 10; ++sweep) {
            sweepGaussSeidel(level, rightHandSide, solution, true);
        }
        return;
    }

    sweepGaussSeidel(level, rightHandSide, solution, false);
    auto& nextLevel = levels[levelIndex + 1U];
    std::ranges::fill(nextLevel.rightHandSide, 0.0);
    const std::size_t nodeCount = level.nodeCount;
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        double product = level.diagonalEntries[node] * solution[node];
        for (std::size_t slot = level.rowOffsets[node]; slot < level.rowOffsets[node + 1U]; ++slot) {
            product -= level.neighborWeights[slot] * solution[level.neighborNodes[slot]];
        }
        nextLevel.rightHandSide[level.aggregateByFineNode[node]] += (rightHandSide[node] - product);
    }
    std::ranges::fill(nextLevel.solution, 0.0);
    const std::uint32_t repetitions =
        (levelIndex + 2U == levels.size() && nextLevel.hasCoarsestCholesky) ? 1U : coarseCycleRepetitions;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        applyMultigridCycle(levels, levelIndex + 1U, nextLevel.rightHandSide, nextLevel.solution);
    }
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        solution[node] += nextLevel.solution[level.aggregateByFineNode[node]];
    }
    sweepGaussSeidel(level, rightHandSide, solution, true);
}

} // namespace

std::expected<std::uint32_t, std::string> solveStiffSurfaceFlowWithAlgebraicMultigrid(
    std::span<const double> diagonalEntriesSquareMeters, std::span<const std::size_t> compressedRowOffsets,
    std::span<const std::uint32_t> compressedNeighborCells, std::span<const double> compressedNeighborWeights,
    std::span<const double> rightHandSideCubicMeters, double relativeTolerance, std::uint32_t maximumIterations,
    std::span<double> deltaDepthOutMeters, std::stop_token cancellation) {
    const std::size_t cellCount = diagonalEntriesSquareMeters.size();
    std::vector<std::uint32_t> fullToActive(cellCount, unassignedAggregateIndex);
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

    AlgebraicMultigridLevel finestLevel{};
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

    std::vector<AlgebraicMultigridLevel> levels;
    levels.reserve(maximumHierarchyLevels);
    levels.push_back(std::move(finestLevel));
    while (levels.back().nodeCount > coarsestTargetNodeCount && levels.size() < maximumHierarchyLevels) {
        std::vector<std::uint32_t> firstAggregates;
        const std::uint32_t firstCoarseCount = buildPairwiseStrongAggregates(levels.back(), firstAggregates);
        if (firstCoarseCount >= (levels.back().nodeCount * 9U) / 10U) {
            break;
        }
        AlgebraicMultigridLevel intermediateLevel =
            buildGalerkinCoarseLevel(levels.back(), firstAggregates, firstCoarseCount);
        std::vector<std::uint32_t> secondAggregates;
        const std::uint32_t secondCoarseCount = buildPairwiseStrongAggregates(intermediateLevel, secondAggregates);
        if (secondCoarseCount < firstCoarseCount) {
            std::vector<std::uint32_t> composedAggregates(levels.back().nodeCount);
            for (std::size_t node = 0U; node < composedAggregates.size(); ++node) {
                composedAggregates[node] = secondAggregates[firstAggregates[node]];
            }
            levels.back().aggregateByFineNode = std::move(composedAggregates);
            levels.push_back(buildGalerkinCoarseLevel(intermediateLevel, secondAggregates, secondCoarseCount));
        } else {
            levels.back().aggregateByFineNode = std::move(firstAggregates);
            levels.push_back(std::move(intermediateLevel));
        }
    }

    for (auto& level : levels) {
        level.rightHandSide.resize(level.nodeCount, 0.0);
        level.solution.resize(level.nodeCount, 0.0);
    }
    auto& coarsest = levels.back();
    if (coarsest.nodeCount <= maximumDenseCholeskyDimension) {
        std::vector<double> lowerTriangle((coarsest.nodeCount * (coarsest.nodeCount + 1U)) / 2U, 0.0);
        for (std::size_t row = 0U; row < coarsest.nodeCount; ++row) {
            const std::size_t rowOffset = (row * (row + 1U)) / 2U;
            lowerTriangle[rowOffset + row] = coarsest.diagonalEntries[row];
            for (std::size_t slot = coarsest.rowOffsets[row]; slot < coarsest.rowOffsets[row + 1U]; ++slot) {
                const std::uint32_t column = coarsest.neighborNodes[slot];
                if (column < row) {
                    lowerTriangle[rowOffset + column] = -coarsest.neighborWeights[slot];
                }
            }
        }
        coarsest.hasCoarsestCholesky = sphericalMultigrid::factorDenseSymmetricPositiveDefinite(
            coarsest.nodeCount, lowerTriangle, coarsest.coarsestCholesky);
    }

    std::vector<double> solution(activeCount, 0.0);
    std::vector<double> residual = activeRightHandSide;
    std::vector<double> preconditioned(activeCount, 0.0);
    std::vector<double> matrixProduct(activeCount, 0.0);

    applyMultigridCycle(levels, 0U, residual, preconditioned);
    std::vector<double> searchDirection = preconditioned;
    const double initialResidualDot = compensatedDotProduct(residual, preconditioned);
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
        world::CompensatedSum curvatureSum{};
        for (std::size_t node = 0U; node < activeCount; ++node) {
            double product = finest.diagonalEntries[node] * searchDirection[node];
            for (std::size_t slot = finest.rowOffsets[node]; slot < finest.rowOffsets[node + 1U]; ++slot) {
                product -= finest.neighborWeights[slot] * searchDirection[finest.neighborNodes[slot]];
            }
            matrixProduct[node] = product;
            world::accumulate(curvatureSum, searchDirection[node] * product);
        }
        const double curvature = world::combined(curvatureSum);
        if (!std::isfinite(curvature) || !(curvature > 0.0)) {
            return std::unexpected("Surface-flow linear solver encountered non-positive symmetric definite curvature");
        }
        const double stepLength = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Surface-flow linear solver produced non-finite step length");
        }
        for (std::size_t node = 0U; node < activeCount; ++node) {
            solution[node] += stepLength * searchDirection[node];
            residual[node] -= stepLength * matrixProduct[node];
        }
        std::ranges::fill(preconditioned, 0.0);
        applyMultigridCycle(levels, 0U, residual, preconditioned);
        const double nextResidualDot = compensatedDotProduct(residual, preconditioned);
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
        for (std::size_t node = 0U; node < activeCount; ++node) {
            searchDirection[node] = preconditioned[node] + directionScale * searchDirection[node];
        }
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
