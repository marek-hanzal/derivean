#include "surface-flow/fn/SurfaceFlowCompressedMatrix.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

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

void ensurePreparedCompressedMatrix(const SurfaceFlowGraph& graph, std::span<const double> edgeWeights,
                                    SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    if (workspace.hasPreparedCompressedMatrix && workspace.compressedRowOffsets.size() == cellCount + 1U &&
        workspace.compressedNeighborCells.size() == totalIncidences &&
        workspace.compressedNeighborWeights.size() == totalIncidences) {
        return;
    }
    workspace.compressedRowOffsets.resize(cellCount + 1U);
    workspace.compressedNeighborCells.resize(totalIncidences);
    workspace.compressedNeighborWeights.resize(totalIncidences);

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
                workspace.compressedNeighborWeights[incidence] = edgeWeights[edgeIndex];
            }
            sortCompressedRowEntries(workspace.compressedNeighborCells.data() + incidenceBegin,
                                     workspace.compressedNeighborWeights.data() + incidenceBegin,
                                     static_cast<std::size_t>(incidenceEnd - incidenceBegin));
        }
    });
    workspace.compressedRowOffsets[cellCount] = totalIncidences;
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
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum localDot{};
        for (std::size_t row = begin; row < end; ++row) {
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
