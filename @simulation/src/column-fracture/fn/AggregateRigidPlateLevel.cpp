#include "column-fracture/fn/AggregateRigidPlateLevel.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture::detail {
namespace {

constexpr std::uint32_t unassignedAggregateSentinel = 0xFFFFFFFFU;

std::uint32_t compactAggregateIdentifiers(std::vector<std::uint32_t>& aggregateByNode,
                                          std::span<const std::uint8_t> aggregateSizes, std::uint32_t rawAggregateCount,
                                          std::vector<std::uint32_t>& remappedIdentifiersScratch) {
    remappedIdentifiersScratch.assign(rawAggregateCount, unassignedAggregateSentinel);
    std::uint32_t compactedCount = 0U;
    for (std::uint32_t aggregateIndex = 0U; aggregateIndex < rawAggregateCount; ++aggregateIndex) {
        if (aggregateSizes[aggregateIndex] > 0U) {
            remappedIdentifiersScratch[aggregateIndex] = compactedCount++;
        }
    }
    for (std::uint32_t& assignedAggregate : aggregateByNode) {
        assignedAggregate = remappedIdentifiersScratch[assignedAggregate];
    }
    return compactedCount;
}

// Deterministic two-ring strength-of-connection aggregation + strongly-connected singleton absorption
// (Vanek, Mandel & Brezina 1996, Computing 56(3):179-196; Adams 2002, IJNME 55(5):519-534; docs/credits.md).
template <typename ForEachStrongNeighbor>
std::uint32_t runTwoRingStrengthAggregation(std::uint32_t nodeCount, std::uint32_t targetSeededSize,
                                            std::uint32_t maximumAbsorbedSize,
                                            ForEachStrongNeighbor&& forEachStrongNeighbor,
                                            std::vector<std::uint8_t>& aggregateSizesScratch,
                                            std::vector<std::uint32_t>& remappedIdentifiersScratch,
                                            std::vector<std::uint32_t>& aggregateByNodeOut) {
    aggregateByNodeOut.assign(nodeCount, unassignedAggregateSentinel);
    aggregateSizesScratch.clear();
    aggregateSizesScratch.reserve(static_cast<std::size_t>(nodeCount) / 4U + 1U);
    std::uint32_t aggregateCount = 0U;

    for (std::uint32_t seedNode = 0U; seedNode < nodeCount; ++seedNode) {
        if (aggregateByNodeOut[seedNode] != unassignedAggregateSentinel) {
            continue;
        }
        aggregateByNodeOut[seedNode] = aggregateCount;
        std::uint32_t currentSize = 1U;
        std::uint32_t firstRingNodes[16] = {};
        std::uint8_t firstRingCount = 0U;
        forEachStrongNeighbor(seedNode, [&](std::uint32_t neighborNode, double) noexcept {
            if (currentSize >= targetSeededSize || aggregateByNodeOut[neighborNode] != unassignedAggregateSentinel) {
                return;
            }
            aggregateByNodeOut[neighborNode] = aggregateCount;
            if (firstRingCount < 16U) {
                firstRingNodes[firstRingCount++] = neighborNode;
            }
            ++currentSize;
        });
        for (std::uint8_t ringIndex = 0U; ringIndex < firstRingCount && currentSize < targetSeededSize; ++ringIndex) {
            forEachStrongNeighbor(firstRingNodes[ringIndex], [&](std::uint32_t outerNode, double) noexcept {
                if (currentSize >= targetSeededSize || aggregateByNodeOut[outerNode] != unassignedAggregateSentinel) {
                    return;
                }
                aggregateByNodeOut[outerNode] = aggregateCount;
                ++currentSize;
            });
        }
        aggregateSizesScratch.push_back(static_cast<std::uint8_t>(std::min<std::uint32_t>(currentSize, 255U)));
        ++aggregateCount;
    }

    // Absorb strongly-connected singletons into their strongest adjacent aggregate without crossing weak faults.
    std::uint32_t absorbedCount = 0U;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const std::uint32_t currentAggregate = aggregateByNodeOut[nodeIndex];
        if (aggregateSizesScratch[currentAggregate] > 1U) {
            continue;
        }
        std::uint32_t bestAggregate = unassignedAggregateSentinel;
        double bestStrength = -1.0;
        forEachStrongNeighbor(nodeIndex, [&](std::uint32_t neighborNode, double strengthWeight) noexcept {
            const std::uint32_t neighborAggregate = aggregateByNodeOut[neighborNode];
            if (neighborAggregate == currentAggregate ||
                aggregateSizesScratch[neighborAggregate] >= maximumAbsorbedSize) {
                return;
            }
            if (strengthWeight > bestStrength) {
                bestStrength = strengthWeight;
                bestAggregate = neighborAggregate;
            }
        });
        if (bestAggregate != unassignedAggregateSentinel) {
            aggregateByNodeOut[nodeIndex] = bestAggregate;
            --aggregateSizesScratch[currentAggregate];
            ++aggregateSizesScratch[bestAggregate];
            ++absorbedCount;
        }
    }

    if (absorbedCount > 0U) {
        return compactAggregateIdentifiers(aggregateByNodeOut, aggregateSizesScratch, aggregateCount,
                                           remappedIdentifiersScratch);
    }
    return aggregateCount;
}

} // namespace

std::uint32_t aggregateFineCellsByStrength(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                           const CompactMembraneGeometry& compactGeometry,
                                           std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                           double strengthThreshold, RigidPlateMultigridWorkspace& workspace,
                                           std::vector<std::uint32_t>& aggregateByCellOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    workspace.buildCellMaximumStiffness.resize(cellCount);
    const auto* neighborCounts = grid.cellPolygonVertexCounts.data();
    const auto* staticLinks = compactGeometry.staticLinks.data();
    const std::uint32_t* neighborData = compactGeometry.neighborIndices.data();
    const double* edgeStiffness = edgeSpringStiffnessNewtonsPerMeter.data();
    double* maximumStiffness = workspace.buildCellMaximumStiffness.data();

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double peakStiffness = 0.0;
                const std::uint8_t degree = neighborCounts[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                    peakStiffness = std::max(peakStiffness, edgeStiffness[staticLinks[baseSlot + slot].edgeIndex]);
                }
                maximumStiffness[cellIndex] = peakStiffness;
            }
        });

    return runTwoRingStrengthAggregation(
        cellCount, 12U, 14U,
        [&](std::uint32_t cellIndex, auto&& visitor) noexcept {
            const std::uint8_t degree = neighborCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                const std::size_t linkSlot = baseSlot + slot;
                const std::uint32_t neighborCell = neighborData[linkSlot];
                const double stiffness = edgeStiffness[staticLinks[linkSlot].edgeIndex];
                if (stiffness > 0.0 && stiffness >= strengthThreshold * maximumStiffness[cellIndex] &&
                    stiffness >= strengthThreshold * maximumStiffness[neighborCell]) {
                    visitor(neighborCell, stiffness);
                }
            }
        },
        workspace.buildAggregateSizes, workspace.buildRemappedIdentifiers, aggregateByCellOut);
}

std::uint32_t aggregateCoarseLevelByStrength(const RigidPlateMultigridLevel& fineLevel, double strengthThreshold,
                                             std::uint32_t maximumAggregateSize,
                                             RigidPlateMultigridWorkspace& workspace,
                                             std::vector<std::uint32_t>& parentByAggregateOut) {
    const std::uint32_t nodeCount = fineLevel.aggregateCount;
    workspace.buildCoarseMaximumCouplingSquared.assign(nodeCount, 0.0);
    workspace.buildCoarseEdgeCouplingSquared.assign(fineLevel.offDiagonalBlocks.size(), 0.0);
    double* maximumCouplingSquared = workspace.buildCoarseMaximumCouplingSquared.data();
    double* edgeCouplingSquared = workspace.buildCoarseEdgeCouplingSquared.data();
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        double peakSquared = 0.0;
        const std::uint32_t rowBegin = fineLevel.rowOffsets[nodeIndex];
        const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
        for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
            double frobeniusSquared = 0.0;
            const auto& block = fineLevel.offDiagonalBlocks[slot];
            for (std::size_t entry = 0U; entry < 9U; ++entry) {
                frobeniusSquared += block[entry] * block[entry];
            }
            edgeCouplingSquared[slot] = frobeniusSquared;
            peakSquared = std::max(peakSquared, frobeniusSquared);
        }
        maximumCouplingSquared[nodeIndex] = peakSquared;
    }

    const double thresholdSquared = strengthThreshold * strengthThreshold;
    return runTwoRingStrengthAggregation(
        nodeCount, maximumAggregateSize, maximumAggregateSize + 2U,
        [&](std::uint32_t nodeIndex, auto&& visitor) noexcept {
            const std::uint32_t rowBegin = fineLevel.rowOffsets[nodeIndex];
            const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
            for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
                const std::uint32_t neighborNode = fineLevel.neighborAggregates[slot];
                const double couplingSquared = edgeCouplingSquared[slot];
                if (strengthThreshold <= 0.0 ||
                    (couplingSquared >= thresholdSquared * maximumCouplingSquared[nodeIndex] &&
                     couplingSquared >= thresholdSquared * maximumCouplingSquared[neighborNode])) {
                    visitor(neighborNode, couplingSquared);
                }
            }
        },
        workspace.buildAggregateSizes, workspace.buildRemappedIdentifiers, parentByAggregateOut);
}

} // namespace derivean::simulation::columnFracture::detail
