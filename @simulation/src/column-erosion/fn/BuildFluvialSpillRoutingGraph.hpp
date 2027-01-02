#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::columnErosion::detail {

// Strict min-heap comparator on (filledElevationMeters, cellIndex) for deterministic Barnes, Lehman & Mulla (2014)
// Priority-Flood depression spill-over on closed spherical Voronoi grids.
struct FluvialPriorityFloodGreater {
    [[nodiscard]] bool operator()(const FluvialPriorityFloodEntry& left,
                                  const FluvialPriorityFloodEntry& right) const noexcept {
        return (left.filledElevationMeters > right.filledElevationMeters) ||
               (left.filledElevationMeters == right.filledElevationMeters && left.cellIndex > right.cellIndex);
    }
};

// Builds a provably cycle-free fluvial drainage graph with Barnes, Lehman & Mulla (2014) Priority-Flood depression
// spill-over across dry pits and flat plateaus, outputting exact descending topological order in
// workspace.sortedCellIndices. Every submerged column (waterMassKilograms > 0) acts as a terminal river-mouth sink;
// on completely waterless planets, the unique global minimum column serves as the sole terminal endorheic sink.
inline void buildFluvialSpillRoutingGraph(const planetColumns::PlanetColumns& columns,
                                          const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                          std::span<const double> routingSurfaceMeters, std::size_t cellChunkSize,
                                          ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        return;
    }

    // 1. Flag local topographic pits before depression filling so arid closed basins retain playa evaporite behavior
    //    even while humid or over-filled pits spill smoothly over their outlet saddle toward the ocean.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double selfElevation = routingSurfaceMeters[cellIndex];
                std::uint8_t isLocalPit = 1U;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
                    if ((selfElevation - routingSurfaceMeters[neighborIndex]) >
                        minimumFluvialRoutingElevationDropMeters) {
                        isLocalPit = 0U;
                        break;
                    }
                }
                workspace.cellIsLocalTopographicPit[cellIndex] = isLocalPit;
                workspace.floodVisitedMask[cellIndex] = 0U;
                workspace.floodSpillParentCellIndices[cellIndex] = cellIndex;
                workspace.floodPopRanks[cellIndex] = 0U;
                workspace.filledRoutingElevationMeters[cellIndex] = selfElevation;
                workspace.minimumDonorPostIncisionElevationMeters[cellIndex] = std::numeric_limits<double>::infinity();
            }
        });

    // 2. Seed Priority-Flood strictly with coastal submerged cells bordering dry land (Barnes, Lehman & Mulla 2014):
    //    interior ocean cells (~70% of an ocean planet) have no dry neighbors and never generate spills, so record
    //    their terminal pop ranks directly without paying O(log N) binary-heap churn. On waterless planets, seed the
    //    unique global minimum column as the sole endorheic sink.
    auto& priorityHeap = workspace.fluvialPriorityFloodHeap;
    auto& pitQueue = workspace.fluvialPriorityFloodPitQueue;
    priorityHeap.clear();
    pitQueue.clear();
    std::uint32_t globalMinimumCell = 0U;
    double globalMinimumElevation = routingSurfaceMeters[0U];
    std::uint32_t submergedSeedCount = 0U;
    std::uint32_t popRank = 0U;
    const double* waterMassData = columns.waterMassKilograms.data();
    const std::uint8_t* neighborCountData = grid.cellPolygonVertexCounts.data();
    const std::uint32_t* incidentNeighborData = compactGeometry.cellIncidentNeighbors.data();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double elevation = routingSurfaceMeters[cellIndex];
        if (elevation < globalMinimumElevation) {
            globalMinimumElevation = elevation;
            globalMinimumCell = cellIndex;
        }
        if (waterMassData[cellIndex] > 0.0) {
            workspace.floodVisitedMask[cellIndex] = 1U;
            workspace.floodSpillParentCellIndices[cellIndex] = cellIndex;
            workspace.filledRoutingElevationMeters[cellIndex] = elevation;
            ++submergedSeedCount;
            bool bordersDryLand = false;
            const std::uint8_t neighborCount = neighborCountData[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                if (!(waterMassData[incidentNeighborData[baseSlot + slot]] > 0.0)) {
                    bordersDryLand = true;
                    break;
                }
            }
            if (bordersDryLand) {
                priorityHeap.push_back(FluvialPriorityFloodEntry{
                    .filledElevationMeters = elevation,
                    .cellIndex = cellIndex,
                });
            } else {
                workspace.floodPopRanks[cellIndex] = popRank;
                workspace.sortedCellIndices[cellCount - 1U - popRank] = cellIndex;
                ++popRank;
            }
        }
    }
    if (submergedSeedCount == 0U) {
        workspace.floodVisitedMask[globalMinimumCell] = 1U;
        workspace.floodSpillParentCellIndices[globalMinimumCell] = globalMinimumCell;
        workspace.filledRoutingElevationMeters[globalMinimumCell] = globalMinimumElevation;
        priorityHeap.push_back(FluvialPriorityFloodEntry{
            .filledElevationMeters = globalMinimumElevation,
            .cellIndex = globalMinimumCell,
        });
    }

    constexpr FluvialPriorityFloodGreater heapComparator{};
    std::make_heap(priorityHeap.begin(), priorityHeap.end(), heapComparator);

    // 3. Deterministic Barnes, Lehman & Mulla (2014, Computers & Geosciences 62:117-127, Algorithm 2) Priority-Flood
    //    expansion with O(1) FIFO pit queue for depressed/flat cells: popped sequence has monotonically non-decreasing
    //    filledElevation and strictly increasing popRank, so reversing into sortedCellIndices yields an exact
    //    descending topological order.
    std::size_t pitQueueHead = 0U;
    while (pitQueueHead < pitQueue.size() || !priorityHeap.empty()) {
        FluvialPriorityFloodEntry current{};
        if (pitQueueHead < pitQueue.size()) {
            current = pitQueue[pitQueueHead++];
        } else {
            std::pop_heap(priorityHeap.begin(), priorityHeap.end(), heapComparator);
            current = priorityHeap.back();
            priorityHeap.pop_back();
        }

        const std::uint32_t cellIndex = current.cellIndex;
        workspace.floodPopRanks[cellIndex] = popRank;
        workspace.sortedCellIndices[cellCount - 1U - popRank] = cellIndex;
        ++popRank;

        const std::uint8_t neighborCount = neighborCountData[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = incidentNeighborData[baseSlot + slot];
            if (workspace.floodVisitedMask[neighborIndex] != 0U) {
                continue;
            }
            workspace.floodVisitedMask[neighborIndex] = 1U;
            workspace.floodSpillParentCellIndices[neighborIndex] = cellIndex;
            const double neighborRawElevation = routingSurfaceMeters[neighborIndex];
            if (neighborRawElevation <= current.filledElevationMeters) {
                workspace.filledRoutingElevationMeters[neighborIndex] = current.filledElevationMeters;
                pitQueue.push_back(FluvialPriorityFloodEntry{
                    .filledElevationMeters = current.filledElevationMeters,
                    .cellIndex = neighborIndex,
                });
            } else {
                workspace.filledRoutingElevationMeters[neighborIndex] = neighborRawElevation;
                priorityHeap.push_back(FluvialPriorityFloodEntry{
                    .filledElevationMeters = neighborRawElevation,
                    .cellIndex = neighborIndex,
                });
                std::push_heap(priorityHeap.begin(), priorityHeap.end(), heapComparator);
            }
        }
    }

    // 4. Assign downslope receivers: steepest descent among strictly lower valid neighbors (decreasing filledElevation
    //    or earlier popRank at equal filledElevation), falling back to floodSpillParent for dry pits and flat sills.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const std::uint32_t spillParent = workspace.floodSpillParentCellIndices[cellIndex];
                if (spillParent == cellIndex || columns.waterMassKilograms[cellIndex] > 0.0) {
                    workspace.downslopeReceiverCellIndices[cellIndex] = cellIndex;
                    workspace.downslopeCenterDistancesMeters[cellIndex] = 1.0;
                    continue;
                }

                const double selfElevation = routingSurfaceMeters[cellIndex];
                const double selfFilledElevation = workspace.filledRoutingElevationMeters[cellIndex];
                const std::uint32_t selfPopRank = workspace.floodPopRanks[cellIndex];
                const bool isInsideDepression =
                    selfFilledElevation > selfElevation + minimumFluvialRoutingElevationDropMeters;

                std::uint32_t bestReceiver = spillParent;
                double bestSlope = 0.0;
                double bestReceiverElevation = routingSurfaceMeters[spillParent];
                double bestDistance = 1.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
                    const double distance = compactGeometry.cellIncidentCenterDistancesMeters[baseSlot + slot];
                    if (neighborIndex == spillParent) {
                        bestDistance = distance;
                    }
                    if (isInsideDepression) {
                        continue;
                    }
                    const double neighborFilledElevation = workspace.filledRoutingElevationMeters[neighborIndex];
                    const bool strictlyEarlierInTopology = (neighborFilledElevation < selfFilledElevation) ||
                                                           (neighborFilledElevation == selfFilledElevation &&
                                                            workspace.floodPopRanks[neighborIndex] < selfPopRank);
                    if (!strictlyEarlierInTopology) {
                        continue;
                    }
                    const double neighborElevation = routingSurfaceMeters[neighborIndex];
                    if (!((selfFilledElevation - neighborFilledElevation) > minimumFluvialRoutingElevationDropMeters)) {
                        continue;
                    }
                    const double slope = (selfFilledElevation - neighborFilledElevation) / distance;
                    if (slope > bestSlope || (slope == bestSlope && (neighborElevation < bestReceiverElevation ||
                                                                     (neighborElevation == bestReceiverElevation &&
                                                                      neighborIndex < bestReceiver)))) {
                        bestSlope = slope;
                        bestReceiver = neighborIndex;
                        bestReceiverElevation = neighborElevation;
                        bestDistance = distance;
                    }
                }
                workspace.downslopeReceiverCellIndices[cellIndex] = bestReceiver;
                workspace.downslopeCenterDistancesMeters[cellIndex] = bestDistance;
            }
        });
}

} // namespace derivean::simulation::columnErosion::detail
