#include "surface-flow/fn/LimitSurfaceFlowFluxes.hpp"

#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow::detail {
namespace {

void scaleEdgeFluxesByDonorLimiter(const SurfaceFlowGraph& graph, SurfaceFlowWorkspace& workspace,
                                   core::WorkQueue* workQueue) {
    const std::size_t edgeCount = graph.edges.size();
    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            const double flux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            const std::uint32_t donor = flux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            workspace.edgeVolumeFluxesCubicMeters[edgeIndex] = flux * workspace.cellOutflowLimiterScales[donor];
        }
    });
}

} // namespace

void applySurfaceFlowPositivityLimiter(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    constexpr int maximumPositivityPasses = 12;
    bool anyNegativeCell = false;
    for (int pass = 0; pass < maximumPositivityPasses; ++pass) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            bool chunkNegative = false;
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double area = graph.cellAreasSquareMeters[cellIndex];
                const double currentVolume = state.cells[cellIndex].mobileDepthMeters * area;
                const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
                double totalOutflow = 0.0;
                double totalInflow = 0.0;
                const std::uint32_t incidenceBegin = graph.cellEdgeOffsets[cellIndex];
                const std::uint32_t incidenceEnd = graph.cellEdgeOffsets[cellIndex + 1U];
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const double signedFlux = static_cast<double>(graph.cellEdgeSigns[incidence]) *
                                              workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[incidence]];
                    if (signedFlux > 0.0) {
                        totalOutflow += signedFlux;
                    } else {
                        totalInflow -= signedFlux;
                    }
                }
                const double netVolume = currentVolume + totalInflow - totalOutflow + boundaryVolume;
                if (netVolume < 0.0 && totalOutflow > 0.0) {
                    chunkNegative = true;
                    const double allowedOutflow = std::max(0.0, currentVolume + totalInflow + boundaryVolume);
                    workspace.cellOutflowLimiterScales[cellIndex] = std::clamp(allowedOutflow / totalOutflow, 0.0, 1.0);
                } else {
                    workspace.cellOutflowLimiterScales[cellIndex] = 1.0;
                }
            }
            workspace.chunkFlags[chunkIndex] = chunkNegative ? 1U : 0U;
        });
        anyNegativeCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) {
            return flag != 0U;
        });
        if (!anyNegativeCell) {
            break;
        }
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
    }
    if (anyNegativeCell) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double area = graph.cellAreasSquareMeters[cellIndex];
                const double availableVolume =
                    std::max(0.0, state.cells[cellIndex].mobileDepthMeters * area +
                                      std::min(0.0, workspace.boundaryVolumeFluxesCubicMeters[cellIndex]));
                double totalOutflow = 0.0;
                const std::uint32_t incidenceBegin = graph.cellEdgeOffsets[cellIndex];
                const std::uint32_t incidenceEnd = graph.cellEdgeOffsets[cellIndex + 1U];
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const double signedFlux = static_cast<double>(graph.cellEdgeSigns[incidence]) *
                                              workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[incidence]];
                    if (signedFlux > 0.0) {
                        totalOutflow += signedFlux;
                    }
                }
                workspace.cellOutflowLimiterScales[cellIndex] =
                    (totalOutflow > availableVolume && totalOutflow > 0.0) ? (availableVolume / totalOutflow) : 1.0;
            }
        });
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
    }
}

} // namespace derivean::simulation::surfaceFlow::detail
