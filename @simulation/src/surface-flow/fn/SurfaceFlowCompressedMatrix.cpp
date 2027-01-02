#include "surface-flow/fn/SurfaceFlowCompressedMatrix.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow::detail {

void sortCompressedRowEntries(std::uint32_t* neighborCells, double* neighborWeights, std::size_t count) noexcept {
    for (std::size_t index = 1U; index < count; ++index) {
        const std::uint32_t keyCell = neighborCells[index];
        const double keyWeight = neighborWeights[index];
        std::size_t position = index;
        while (position > 0U && neighborCells[position - 1U] > keyCell) {
            neighborCells[position] = neighborCells[position - 1U];
            neighborWeights[position] = neighborWeights[position - 1U];
            --position;
        }
        neighborCells[position] = keyCell;
        neighborWeights[position] = keyWeight;
    }
}

double sumSurfaceFlowChunkPartials(std::span<const double> chunkPartials) noexcept {
    // Strict ordered reduction across fixed chunks guarantees bitwise 1T == NT equality.
    world::CompensatedSum total{};
    for (double value : chunkPartials) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

namespace {

[[nodiscard]] std::uint64_t computeCompressedTopologySignature(const SurfaceFlowGraph& graph) noexcept {
    std::uint64_t hashValue = 14695981039346656037ULL;
    const auto mixValue = [&hashValue](std::uint64_t value) noexcept {
        hashValue ^= value;
        hashValue *= 1099511628211ULL;
    };
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph.edges.size();
    const std::size_t incidenceCount = graph.cellEdgeIndices.size();
    mixValue(cellCount);
    mixValue(edgeCount);
    mixValue(incidenceCount);
    if (edgeCount > 0U) {
        const std::size_t stride = std::max<std::size_t>(1U, edgeCount / 16U);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; edgeIndex += stride) {
            mixValue(graph.edges[edgeIndex].firstCellIndex);
            mixValue(graph.edges[edgeIndex].secondCellIndex);
        }
        mixValue(graph.edges.back().firstCellIndex);
        mixValue(graph.edges.back().secondCellIndex);
    }
    if (incidenceCount > 0U) {
        mixValue(graph.cellEdgeIndices.front());
        mixValue(graph.cellEdgeIndices.back());
    }
    return hashValue;
}

void sortCompressedRowTopologyEntries(std::uint32_t* neighborCells, std::uint32_t* edgeIndices,
                                      std::size_t count) noexcept {
    for (std::size_t index = 1U; index < count; ++index) {
        const std::uint32_t keyCell = neighborCells[index];
        const std::uint32_t keyEdge = edgeIndices[index];
        std::size_t position = index;
        while (position > 0U && neighborCells[position - 1U] > keyCell) {
            neighborCells[position] = neighborCells[position - 1U];
            edgeIndices[position] = edgeIndices[position - 1U];
            --position;
        }
        neighborCells[position] = keyCell;
        edgeIndices[position] = keyEdge;
    }
}

} // namespace

void ensureCachedCompressedTopology(const SurfaceFlowGraph& graph, SurfaceFlowWorkspace& workspace,
                                    core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph.edges.size();
    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    const std::uint64_t topologyHash = computeCompressedTopologySignature(graph);
    if (workspace.hasCachedCompressedTopology && workspace.cachedCompressedCellCount == cellCount &&
        workspace.cachedCompressedEdgeCount == edgeCount &&
        workspace.cachedCompressedIncidenceCount == totalIncidences &&
        workspace.cachedCompressedTopologyHash == topologyHash &&
        workspace.compressedRowOffsets.size() == cellCount + 1U &&
        workspace.compressedNeighborCells.size() == totalIncidences &&
        workspace.compressedSortedEdgeIndices.size() == totalIncidences) {
        return;
    }

    workspace.compressedRowOffsets.resize(cellCount + 1U);
    workspace.compressedNeighborCells.resize(totalIncidences);
    workspace.compressedSortedEdgeIndices.resize(totalIncidences);

    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t row = begin; row < end; ++row) {
            const std::uint32_t incidenceBegin = offsetsData[row];
            const std::uint32_t incidenceEnd = offsetsData[row + 1U];
            workspace.compressedRowOffsets[row] = static_cast<std::size_t>(incidenceBegin);
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const auto& edge = edgesData[edgeIndex];
                workspace.compressedNeighborCells[incidence] =
                    edge.firstCellIndex == static_cast<std::uint32_t>(row) ? edge.secondCellIndex : edge.firstCellIndex;
                workspace.compressedSortedEdgeIndices[incidence] = edgeIndex;
            }
            sortCompressedRowTopologyEntries(workspace.compressedNeighborCells.data() + incidenceBegin,
                                             workspace.compressedSortedEdgeIndices.data() + incidenceBegin,
                                             static_cast<std::size_t>(incidenceEnd - incidenceBegin));
        }
    });
    workspace.compressedRowOffsets[cellCount] = totalIncidences;
    workspace.cachedCompressedCellCount = cellCount;
    workspace.cachedCompressedEdgeCount = edgeCount;
    workspace.cachedCompressedIncidenceCount = totalIncidences;
    workspace.cachedCompressedTopologyHash = topologyHash;
    workspace.hasCachedCompressedTopology = true;
}

void ensurePreparedCompressedMatrix(const SurfaceFlowGraph& graph, std::span<const double> edgeWeights,
                                    SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    if (workspace.hasPreparedCompressedMatrix && workspace.compressedRowOffsets.size() == cellCount + 1U &&
        workspace.compressedNeighborCells.size() == totalIncidences &&
        workspace.compressedNeighborWeights.size() == totalIncidences) {
        return;
    }
    ensureCachedCompressedTopology(graph, workspace, workQueue);
    workspace.compressedNeighborWeights.resize(totalIncidences);

    const std::size_t* offsetsData = workspace.compressedRowOffsets.data();
    const std::uint32_t* sortedEdgeIndices = workspace.compressedSortedEdgeIndices.data();
    double* neighborWeights = workspace.compressedNeighborWeights.data();
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t row = begin; row < end; ++row) {
            const std::size_t slotBegin = offsetsData[row];
            const std::size_t slotEnd = offsetsData[row + 1U];
            for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                neighborWeights[slot] = edgeWeights[sortedEdgeIndices[slot]];
            }
        }
    });
}

double multiplyCompressedSystemMatrixAndDot(std::span<const double> diagonalEntries,
                                            std::span<const std::size_t> rowOffsets,
                                            std::span<const std::uint32_t> neighborCells,
                                            std::span<const double> neighborWeights,
                                            std::span<const double> inputVector, std::span<double> outputVector,
                                            std::vector<double>* chunkPartials, core::WorkQueue* workQueue) {
    const std::size_t cellCount = diagonalEntries.size();
    if (chunkPartials != nullptr) {
        const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
        chunkPartials->resize(chunkCount);
    }
    const double* diagonals = diagonalEntries.data();
    const std::size_t* offsets = rowOffsets.data();
    const std::uint32_t* neighbors = neighborCells.data();
    const double* weights = neighborWeights.data();
    const double* input = inputVector.data();
    double* output = outputVector.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        namespace highway = hwy::HWY_NAMESPACE;
        const highway::ScalableTag<double> doubleTag;
        const std::size_t laneCount = highway::Lanes(doubleTag);
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum localDot{};
        planetColumns::HighwayCompensatedAccumulator dotAccumulator(doubleTag);
        std::size_t row = begin;
        if (chunkPartials != nullptr && laneCount <= 16U) {
            alignas(64) double laneOutputs[16];
            for (; row + laneCount <= end; row += laneCount) {
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const std::size_t cellIndex = row + lane;
                    double rowValue = diagonals[cellIndex] * input[cellIndex];
                    const std::size_t slotBegin = offsets[cellIndex];
                    const std::size_t slotEnd = offsets[cellIndex + 1U];
                    for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                        rowValue -= weights[slot] * input[neighbors[slot]];
                    }
                    laneOutputs[lane] = rowValue;
                }
                const auto outputVector = highway::Load(doubleTag, laneOutputs);
                highway::StoreU(outputVector, doubleTag, output + row);
                dotAccumulator.accumulate(highway::Mul(highway::LoadU(doubleTag, input + row), outputVector));
            }
            dotAccumulator.flushInto(localDot);
        }
        for (; row < end; ++row) {
            double rowValue = diagonals[row] * input[row];
            const std::size_t slotBegin = offsets[row];
            const std::size_t slotEnd = offsets[row + 1U];
            for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                rowValue -= weights[slot] * input[neighbors[slot]];
            }
            output[row] = rowValue;
            if (chunkPartials != nullptr) {
                world::accumulate(localDot, input[row] * rowValue);
            }
        }
        if (chunkPartials != nullptr) {
            (*chunkPartials)[chunkIndex] = world::combined(localDot);
        }
    });
    return chunkPartials != nullptr ? sumSurfaceFlowChunkPartials(*chunkPartials) : 0.0;
}

} // namespace derivean::simulation::surfaceFlow::detail
