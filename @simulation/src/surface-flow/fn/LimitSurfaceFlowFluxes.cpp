#include "surface-flow/fn/LimitSurfaceFlowFluxes.hpp"

#include "matter/fn/MaterialTotals.hpp"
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
    const auto* edgesData = graph.edges.data();
    double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* limiterScalesData = workspace.cellOutflowLimiterScales.data();
    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = edgesData[edgeIndex];
            const double flux = edgeFluxesData[edgeIndex];
            const std::uint32_t donor = flux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            edgeFluxesData[edgeIndex] = flux * limiterScalesData[donor];
        }
    });
}

} // namespace

bool applySurfaceFlowPositivityLimiter(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t cellChunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const bool useCellStructureOfArrays =
        workspace.cellStructureOfArrays.valid && workspace.cellStructureOfArrays.mobileDepthMeters.size() == cellCount;
    const double* cachedMobileDepths =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.mobileDepthMeters.data() : nullptr;
    const double* cellAreasData = graph.cellAreasSquareMeters.data();
    const std::uint32_t* offsetsData = graph.cellEdgeOffsets.data();
    const std::uint32_t* edgeIndicesData = graph.cellEdgeIndices.data();
    const std::int8_t* edgeSignsData = graph.cellEdgeSigns.data();
    const double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* boundaryFluxesData = workspace.boundaryVolumeFluxesCubicMeters.data();
    double* limiterScalesData = workspace.cellOutflowLimiterScales.data();
    double* nextVolumesData = workspace.nextMobileVolumesCubicMeters.data();

    workspace.chunkPartialSums.resize(cellChunkCount);
    constexpr int maximumPositivityPasses = 12;
    bool anyNegativeCell = false;
    bool computedFinalVolumes = false;
    for (int pass = 0; pass < maximumPositivityPasses; ++pass) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            bool chunkNegative = false;
            world::CompensatedSum chunkBoundaryFlux{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double area = cellAreasData[cellIndex];
                const double currentVolume = (useCellStructureOfArrays ? cachedMobileDepths[cellIndex]
                                                                       : state.cells[cellIndex].mobileDepthMeters) *
                                             area;
                const double boundaryVolume = boundaryFluxesData[cellIndex];
                if (pass == 0) {
                    world::accumulate(chunkBoundaryFlux, boundaryVolume);
                }
                double totalOutflow = 0.0;
                double totalInflow = 0.0;
                double netFluxOut = 0.0;
                const std::uint32_t incidenceBegin = offsetsData[cellIndex];
                const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const double signedFlux =
                        static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndicesData[incidence]];
                    netFluxOut += signedFlux;
                    if (signedFlux > 0.0) {
                        totalOutflow += signedFlux;
                    } else {
                        totalInflow -= signedFlux;
                    }
                }
                const double netVolume = currentVolume + totalInflow - totalOutflow + boundaryVolume;
                nextVolumesData[cellIndex] = snapDrainedVolumeRoundoffDust(currentVolume - netFluxOut + boundaryVolume,
                                                                           currentVolume, totalOutflow);
                if (netVolume < 0.0 && totalOutflow > 0.0) {
                    chunkNegative = true;
                    const double allowedOutflow = std::max(0.0, currentVolume + totalInflow + boundaryVolume);
                    limiterScalesData[cellIndex] = std::clamp(allowedOutflow / totalOutflow, 0.0, 1.0);
                } else {
                    limiterScalesData[cellIndex] = 1.0;
                }
            }
            if (pass == 0) {
                workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryFlux);
            }
            workspace.chunkFlags[chunkIndex] = chunkNegative ? 1U : 0U;
        });
        anyNegativeCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) {
            return flag != 0U;
        });
        if (!anyNegativeCell) {
            computedFinalVolumes = true;
            break;
        }
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
    }
    if (anyNegativeCell) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double area = cellAreasData[cellIndex];
                const double availableVolume =
                    std::max(0.0, (useCellStructureOfArrays ? cachedMobileDepths[cellIndex]
                                                            : state.cells[cellIndex].mobileDepthMeters) *
                                          area +
                                      std::min(0.0, boundaryFluxesData[cellIndex]));
                double totalOutflow = 0.0;
                const std::uint32_t incidenceBegin = offsetsData[cellIndex];
                const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const double signedFlux =
                        static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndicesData[incidence]];
                    if (signedFlux > 0.0) {
                        totalOutflow += signedFlux;
                    }
                }
                limiterScalesData[cellIndex] =
                    (totalOutflow > availableVolume && totalOutflow > 0.0) ? (availableVolume / totalOutflow) : 1.0;
            }
        });
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
    }
    return computedFinalVolumes;
}

} // namespace derivean::simulation::surfaceFlow::detail
