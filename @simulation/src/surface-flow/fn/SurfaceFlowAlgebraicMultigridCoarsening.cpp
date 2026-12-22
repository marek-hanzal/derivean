#include "surface-flow/fn/SurfaceFlowAlgebraicMultigridInternal.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::surfaceFlow::detail {
namespace {

struct NeighborWeightEntry {
    std::uint32_t neighborNode = 0U;
    double weight = 0.0;
};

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
            const std::uint32_t aggregateIdentifier = nextAggregate++;
            aggregateByNode[node] = aggregateIdentifier;
            aggregateByNode[bestPartner] = aggregateIdentifier;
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
    for (std::uint32_t aggregateIdentifier : aggregateByFineNode) {
        ++childCounts[aggregateIdentifier];
    }
    std::vector<std::uint32_t> childOffsets(static_cast<std::size_t>(coarseNodeCount) + 1U, 0U);
    for (std::uint32_t aggregateIdentifier = 0U; aggregateIdentifier < coarseNodeCount; ++aggregateIdentifier) {
        childOffsets[aggregateIdentifier + 1U] = childOffsets[aggregateIdentifier] + childCounts[aggregateIdentifier];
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
    for (std::uint32_t aggregateIdentifier = 0U; aggregateIdentifier < coarseNodeCount; ++aggregateIdentifier) {
        rowBuffer.clear();
        double excessSum = 0.0;
        for (std::uint32_t childSlot = childOffsets[aggregateIdentifier];
             childSlot < childOffsets[aggregateIdentifier + 1U]; ++childSlot) {
            const std::uint32_t fineNode = childNodes[childSlot];
            excessSum += fineLevel.excessDiagonalEntries[fineNode];
            for (std::size_t slot = fineLevel.rowOffsets[fineNode]; slot < fineLevel.rowOffsets[fineNode + 1U];
                 ++slot) {
                const std::uint32_t coarseNeighbor = aggregateByFineNode[fineLevel.neighborNodes[slot]];
                if (coarseNeighbor == aggregateIdentifier) {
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
        coarse.rowOffsets[aggregateIdentifier] = coarse.neighborNodes.size();
        double offDiagonalSum = 0.0;
        for (const auto& entry : rowBuffer) {
            coarse.neighborNodes.push_back(entry.neighborNode);
            coarse.neighborWeights.push_back(entry.weight);
            offDiagonalSum += entry.weight;
        }
        coarse.excessDiagonalEntries[aggregateIdentifier] = excessSum;
        coarse.diagonalEntries[aggregateIdentifier] = excessSum + offDiagonalSum;
        coarse.inverseDiagonalEntries[aggregateIdentifier] = 1.0 / coarse.diagonalEntries[aggregateIdentifier];
    }
    coarse.rowOffsets[coarseNodeCount] = coarse.neighborNodes.size();
    return coarse;
}

} // namespace

void buildCoarseAlgebraicMultigridLevels(std::vector<AlgebraicMultigridLevel>& levels) {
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
}

} // namespace derivean::simulation::surfaceFlow::detail
