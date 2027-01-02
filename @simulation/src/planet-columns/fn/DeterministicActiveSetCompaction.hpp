// Deterministic two-pass parallel active-set index compaction and 1-ring halo expansion for conservative Osher &
// Sanders (1983) / Berger & Oliger (1984) local time-stepping (1T == NT bit-exact, strictly ascending uint32_t indices,
// zero atomics, zero per-step heap allocations once workspace capacity warms).
#pragma once

#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::planetColumns {

inline constexpr std::uint64_t activeSetDenseFallbackPercentThreshold = 80ULL;

struct ActiveSetCompactionSummary {
    bool useActiveSet = false;
    std::uint32_t activeAndHaloCellCount = 0U;
    std::uint32_t activeEdgeCount = 0U;
};

[[nodiscard]] inline bool shouldUseActiveSetForCount(std::size_t activeItemCount, std::size_t totalItemCount) noexcept {
    if (totalItemCount == 0U) {
        return false;
    }
    return static_cast<std::uint64_t>(activeItemCount) * 100ULL <=
           static_cast<std::uint64_t>(totalItemCount) * activeSetDenseFallbackPercentThreshold;
}

// Two-pass deterministic chunk count + prefix-sum scatter producing strictly ascending uint32_t indices with zero
// atomics and bitwise identical output across any worker count (1T == NT).
inline void compactActiveMaskToSortedIndices(std::span<const std::uint8_t> activeFlags, std::size_t chunkSize,
                                             std::vector<std::uint32_t>& chunkCountsScratch,
                                             std::vector<std::uint32_t>& chunkOffsetsScratch,
                                             std::vector<std::uint32_t>& compactedIndicesOut,
                                             core::WorkQueue* workQueue) {
    const std::size_t itemCount = activeFlags.size();
    if (itemCount == 0U) {
        compactedIndicesOut.clear();
        return;
    }
    const std::size_t chunkCount = computeDeterministicChunkCount(itemCount, chunkSize);
    chunkCountsScratch.resize(chunkCount);
    chunkOffsetsScratch.resize(chunkCount);

    const std::uint8_t* flagsPointer = activeFlags.data();
    std::uint32_t* countsPointer = chunkCountsScratch.data();
    dispatchDeterministicChunks(itemCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    std::uint32_t localCount = 0U;
                                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                        if (flagsPointer[index] != 0U) {
                                            ++localCount;
                                        }
                                    }
                                    countsPointer[chunkIndex] = localCount;
                                });

    std::uint32_t totalActiveCount = 0U;
    std::uint32_t* offsetsPointer = chunkOffsetsScratch.data();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        offsetsPointer[chunkIndex] = totalActiveCount;
        totalActiveCount += countsPointer[chunkIndex];
    }

    compactedIndicesOut.resize(totalActiveCount);
    if (totalActiveCount == 0U) {
        return;
    }

    std::uint32_t* outputPointer = compactedIndicesOut.data();
    dispatchDeterministicChunks(itemCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    if (countsPointer[chunkIndex] == 0U) {
                                        return;
                                    }
                                    std::uint32_t writePosition = offsetsPointer[chunkIndex];
                                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                        if (flagsPointer[index] != 0U) {
                                            outputPointer[writePosition++] = static_cast<std::uint32_t>(index);
                                        }
                                    }
                                });
}

// Expands fine/exposed core cells to active edges (at least one core endpoint) and 1-ring halo cells (any cell
// incident to an active edge), applying the 80% automatic dense fallback before compacting strictly ascending indices.
[[nodiscard]] inline ActiveSetCompactionSummary buildActiveEdgesAndHaloIndexSets(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CompactColumnGridGeometry* compactGeometry,
    std::span<const std::uint8_t> coreActiveCellFlags, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    std::vector<std::uint8_t>& edgeIsActiveFlagsOut, std::vector<std::uint8_t>& cellIsActiveOrHaloFlagsOut,
    std::vector<std::uint32_t>& chunkCountsScratch, std::vector<std::uint32_t>& chunkOffsetsScratch,
    std::vector<std::uint32_t>& activeAndHaloCellIndicesOut, std::vector<std::uint32_t>& activeEdgeIndicesOut,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = coreActiveCellFlags.size();
    const std::size_t edgeCount = grid.edges.size();
    ActiveSetCompactionSummary summary{};
    if (cellCount == 0U || edgeCount == 0U) {
        activeAndHaloCellIndicesOut.clear();
        activeEdgeIndicesOut.clear();
        return summary;
    }

    edgeIsActiveFlagsOut.resize(edgeCount);
    cellIsActiveOrHaloFlagsOut.resize(cellCount);
    const std::uint8_t* coreFlagsPointer = coreActiveCellFlags.data();
    std::uint8_t* edgeActivePointer = edgeIsActiveFlagsOut.data();
    const bool hasCompactEndpoints = (compactGeometry != nullptr && compactGeometry->edgeEndpoints.size() == edgeCount);

    dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            if (hasCompactEndpoints) {
                const auto* endpointsPointer = compactGeometry->edgeEndpoints.data();
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto endpoints = endpointsPointer[edgeIndex];
                    edgeActivePointer[edgeIndex] =
                        (coreFlagsPointer[endpoints.firstCellIndex] | coreFlagsPointer[endpoints.secondCellIndex]) != 0U
                            ? 1U
                            : 0U;
                }
            } else {
                const auto* edgesPointer = grid.edges.data();
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = edgesPointer[edgeIndex];
                    edgeActivePointer[edgeIndex] =
                        (coreFlagsPointer[edge.firstCellIndex] | coreFlagsPointer[edge.secondCellIndex]) != 0U ? 1U
                                                                                                               : 0U;
                }
            }
        });

    const std::size_t cellChunkCount = computeDeterministicChunkCount(cellCount, cellChunkSize);
    chunkCountsScratch.resize(cellChunkCount);
    chunkOffsetsScratch.resize(cellChunkCount);
    std::uint8_t* activeOrHaloPointer = cellIsActiveOrHaloFlagsOut.data();
    std::uint32_t* cellCountsPointer = chunkCountsScratch.data();

    dispatchDeterministicChunks(cellCount, cellChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    std::uint32_t localActiveOrHaloCount = 0U;
                                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                                        std::uint8_t flag = coreFlagsPointer[cellIndex];
                                        if (flag == 0U) {
                                            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                                            const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                                            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                                                if (edgeActivePointer[incidentEdges[slot]] != 0U) {
                                                    flag = 1U;
                                                    break;
                                                }
                                            }
                                        }
                                        activeOrHaloPointer[cellIndex] = flag;
                                        localActiveOrHaloCount += static_cast<std::uint32_t>(flag);
                                    }
                                    cellCountsPointer[chunkIndex] = localActiveOrHaloCount;
                                });

    std::uint32_t totalActiveOrHaloCells = 0U;
    std::uint32_t* cellOffsetsPointer = chunkOffsetsScratch.data();
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        cellOffsetsPointer[chunkIndex] = totalActiveOrHaloCells;
        totalActiveOrHaloCells += cellCountsPointer[chunkIndex];
    }

    summary.activeAndHaloCellCount = totalActiveOrHaloCells;
    if (!shouldUseActiveSetForCount(totalActiveOrHaloCells, cellCount)) {
        summary.useActiveSet = false;
        activeAndHaloCellIndicesOut.clear();
        activeEdgeIndicesOut.clear();
        return summary;
    }

    summary.useActiveSet = true;
    activeAndHaloCellIndicesOut.resize(totalActiveOrHaloCells);
    if (totalActiveOrHaloCells > 0U) {
        std::uint32_t* activeCellsPointer = activeAndHaloCellIndicesOut.data();
        dispatchDeterministicChunks(cellCount, cellChunkSize, workQueue,
                                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                        if (cellCountsPointer[chunkIndex] == 0U) {
                                            return;
                                        }
                                        std::uint32_t writePosition = cellOffsetsPointer[chunkIndex];
                                        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                                            if (activeOrHaloPointer[cellIndex] != 0U) {
                                                activeCellsPointer[writePosition++] =
                                                    static_cast<std::uint32_t>(cellIndex);
                                            }
                                        }
                                    });
    }

    compactActiveMaskToSortedIndices(edgeIsActiveFlagsOut, edgeChunkSize, chunkCountsScratch, chunkOffsetsScratch,
                                     activeEdgeIndicesOut, workQueue);
    summary.activeEdgeCount = static_cast<std::uint32_t>(activeEdgeIndicesOut.size());
    return summary;
}

} // namespace derivean::simulation::planetColumns
