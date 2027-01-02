// Cohesive surface-flow FCT positivity limiter and conservative drained-donor roundoff residual absorption (~274
// lines).
#include "surface-flow/fn/LimitSurfaceFlowFluxes.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::surfaceFlow::detail {
namespace {

inline constexpr std::uint8_t chunkFlagNegativeCell = 1U;
inline constexpr std::uint8_t chunkFlagDrainedDonorResidual = 2U;
inline constexpr std::uint32_t invalidEdgeIndex = std::numeric_limits<std::uint32_t>::max();

struct SurfaceFlowLimiterViews {
    const double* cachedMobileDepths = nullptr;
    const double* cellAreasData = nullptr;
    const std::uint32_t* offsetsData = nullptr;
    const std::uint32_t* edgeIndicesData = nullptr;
    const std::int8_t* edgeSignsData = nullptr;
    double* edgeFluxesData = nullptr;
    const double* boundaryFluxesData = nullptr;
};

struct CellIncidentFluxSummary {
    double totalOutflow = 0.0;
    double totalInflow = 0.0;
    double netFluxOut = 0.0;
    double dominantOutgoingFlux = 0.0;
    std::uint32_t dominantIncidence = invalidEdgeIndex;
};

[[nodiscard]] SurfaceFlowLimiterViews buildLimiterViews(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                                        SurfaceFlowWorkspace& workspace) noexcept {
    const bool useCellStructureOfArrays =
        workspace.cellStructureOfArrays.valid &&
        workspace.cellStructureOfArrays.mobileDepthMeters.size() == state.cells.size();
    return SurfaceFlowLimiterViews{
        .cachedMobileDepths =
            useCellStructureOfArrays ? workspace.cellStructureOfArrays.mobileDepthMeters.data() : nullptr,
        .cellAreasData = graph.cellAreasSquareMeters.data(),
        .offsetsData = graph.cellEdgeOffsets.data(),
        .edgeIndicesData = graph.cellEdgeIndices.data(),
        .edgeSignsData = graph.cellEdgeSigns.data(),
        .edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data(),
        .boundaryFluxesData = workspace.boundaryVolumeFluxesCubicMeters.data(),
    };
}

[[nodiscard]] double computeCellCurrentVolume(const SurfaceFlowLimiterViews& views, const SurfaceFlowState& state,
                                              std::size_t cellIndex) noexcept {
    const double mobileDepth = views.cachedMobileDepths != nullptr ? views.cachedMobileDepths[cellIndex]
                                                                   : state.cells[cellIndex].mobileDepthMeters;
    return mobileDepth * views.cellAreasData[cellIndex];
}

[[nodiscard]] CellIncidentFluxSummary scanCellIncidentFluxes(const SurfaceFlowLimiterViews& views,
                                                             std::size_t cellIndex) noexcept {
    CellIncidentFluxSummary summary{};
    const std::uint32_t incidenceBegin = views.offsetsData[cellIndex];
    const std::uint32_t incidenceEnd = views.offsetsData[cellIndex + 1U];
    for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
        const double signedFlux = static_cast<double>(views.edgeSignsData[incidence]) *
                                  views.edgeFluxesData[views.edgeIndicesData[incidence]];
        summary.netFluxOut += signedFlux;
        if (signedFlux > 0.0) {
            summary.totalOutflow += signedFlux;
            if (signedFlux > summary.dominantOutgoingFlux) {
                summary.dominantOutgoingFlux = signedFlux;
                summary.dominantIncidence = incidence;
            }
        } else {
            summary.totalInflow -= signedFlux;
        }
    }
    return summary;
}

[[nodiscard]] bool isZeroInflowDrainedRoundoffResidual(double rawNextVolume, double currentVolume, double totalInflow,
                                                       double totalOutflow, double boundaryVolume) noexcept {
    return totalInflow == 0.0 && !(boundaryVolume > 0.0) && totalOutflow > 0.0 && currentVolume > 0.0 &&
           rawNextVolume > 0.0 && rawNextVolume <= 4.0 * std::numeric_limits<double>::epsilon() * currentVolume;
}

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

// Conservatively absorbs sub-4-ULP drainage roundoff remainders on zero-inflow donor cells onto each donor's dominant
// outgoing edge flux so donor volume reaches exact 0.0 while receiver volume gains the exact remainder (sum(delta V)
// == 0 identically). Because totalInflow == 0, every non-zero incident edge of a qualifying cell is outgoing, so no
// neighbor can modify any of its incident edges and every edge has at most one writer in the edge-parallel update.
[[nodiscard]] bool absorbDrainedDonorRoundoffResiduals(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                                       const SurfaceFlowLimiterViews& views,
                                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();
    workspace.drainedDonorEdgeIndices.resize(cellCount);
    workspace.drainedDonorAdjustedEdgeFluxesCubicMeters.resize(cellCount);
    std::uint32_t* adjustedEdgeIndicesData = workspace.drainedDonorEdgeIndices.data();
    double* adjustedEdgeFluxesData = workspace.drainedDonorAdjustedEdgeFluxesCubicMeters.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        bool chunkAdjusted = false;
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            adjustedEdgeIndicesData[cellIndex] = invalidEdgeIndex;
            const double currentVolume = computeCellCurrentVolume(views, state, cellIndex);
            const double boundaryVolume = views.boundaryFluxesData[cellIndex];
            const CellIncidentFluxSummary summary = scanCellIncidentFluxes(views, cellIndex);
            const double rawNextVolume = currentVolume - summary.netFluxOut + boundaryVolume;
            if (summary.dominantIncidence == invalidEdgeIndex ||
                !isZeroInflowDrainedRoundoffResidual(rawNextVolume, currentVolume, summary.totalInflow,
                                                     summary.totalOutflow, boundaryVolume)) {
                continue;
            }
            const std::uint32_t incidenceBegin = views.offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = views.offsetsData[cellIndex + 1U];
            const auto evaluateCandidateNextVolume = [&](double proposedOutgoingFlux) noexcept {
                double candidateNetFluxOut = 0.0;
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const double signedFlux = (incidence == summary.dominantIncidence)
                                                  ? proposedOutgoingFlux
                                                  : (static_cast<double>(views.edgeSignsData[incidence]) *
                                                     views.edgeFluxesData[views.edgeIndicesData[incidence]]);
                    candidateNetFluxOut += signedFlux;
                }
                return currentVolume - candidateNetFluxOut + boundaryVolume;
            };
            double candidateOutgoingFlux = summary.dominantOutgoingFlux + rawNextVolume;
            double verifiedNextVolume = evaluateCandidateNextVolume(candidateOutgoingFlux);
            if (verifiedNextVolume < 0.0) {
                candidateOutgoingFlux = std::nextafter(candidateOutgoingFlux, 0.0);
                verifiedNextVolume = evaluateCandidateNextVolume(candidateOutgoingFlux);
            } else if (verifiedNextVolume > 0.0) {
                const double nudgedOutgoingFlux =
                    std::nextafter(candidateOutgoingFlux, std::numeric_limits<double>::infinity());
                const double nudgedNextVolume = evaluateCandidateNextVolume(nudgedOutgoingFlux);
                if (nudgedNextVolume == 0.0) {
                    candidateOutgoingFlux = nudgedOutgoingFlux;
                    verifiedNextVolume = nudgedNextVolume;
                }
            }
            if (verifiedNextVolume == 0.0 && candidateOutgoingFlux > summary.dominantOutgoingFlux) {
                adjustedEdgeIndicesData[cellIndex] = views.edgeIndicesData[summary.dominantIncidence];
                adjustedEdgeFluxesData[cellIndex] =
                    static_cast<double>(views.edgeSignsData[summary.dominantIncidence]) * candidateOutgoingFlux;
                chunkAdjusted = true;
            }
        }
        workspace.chunkFlags[chunkIndex] = chunkAdjusted ? 1U : 0U;
    });

    if (!std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
            return flag != 0U;
        })) {
        return false;
    }

    const auto* edgesData = graph.edges.data();
    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = edgesData[edgeIndex];
            const double flux = views.edgeFluxesData[edgeIndex];
            const std::uint32_t donor = flux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            if (adjustedEdgeIndicesData[donor] == static_cast<std::uint32_t>(edgeIndex)) {
                views.edgeFluxesData[edgeIndex] = adjustedEdgeFluxesData[donor];
            }
        }
    });
    return true;
}

} // namespace

bool applySurfaceFlowPositivityLimiter(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t cellChunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const SurfaceFlowLimiterViews views = buildLimiterViews(graph, state, workspace);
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
            std::uint8_t chunkFlagBits = 0U;
            world::CompensatedSum chunkBoundaryFlux{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double currentVolume = computeCellCurrentVolume(views, state, cellIndex);
                const double boundaryVolume = views.boundaryFluxesData[cellIndex];
                if (pass == 0) {
                    world::accumulate(chunkBoundaryFlux, boundaryVolume);
                }
                const CellIncidentFluxSummary summary = scanCellIncidentFluxes(views, cellIndex);
                const double netVolume = currentVolume + summary.totalInflow - summary.totalOutflow + boundaryVolume;
                const double rawNextVolume = currentVolume - summary.netFluxOut + boundaryVolume;
                nextVolumesData[cellIndex] = std::max(0.0, rawNextVolume);
                if (netVolume < 0.0 && summary.totalOutflow > 0.0) {
                    chunkFlagBits |= chunkFlagNegativeCell;
                    const double allowedOutflow = std::max(0.0, currentVolume + summary.totalInflow + boundaryVolume);
                    limiterScalesData[cellIndex] = std::clamp(allowedOutflow / summary.totalOutflow, 0.0, 1.0);
                } else {
                    limiterScalesData[cellIndex] = 1.0;
                    if (isZeroInflowDrainedRoundoffResidual(rawNextVolume, currentVolume, summary.totalInflow,
                                                            summary.totalOutflow, boundaryVolume)) {
                        chunkFlagBits |= chunkFlagDrainedDonorResidual;
                    }
                }
            }
            if (pass == 0) {
                workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryFlux);
            }
            workspace.chunkFlags[chunkIndex] = chunkFlagBits;
        });
        anyNegativeCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
            return (flag & chunkFlagNegativeCell) != 0U;
        });
        if (!anyNegativeCell) {
            const bool anyDrainedDonorResidual =
                std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
                    return (flag & chunkFlagDrainedDonorResidual) != 0U;
                });
            computedFinalVolumes = !anyDrainedDonorResidual ||
                                   !absorbDrainedDonorRoundoffResiduals(graph, state, views, workspace, workQueue);
            break;
        }
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
    }
    if (anyNegativeCell) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double availableVolume = std::max(0.0, computeCellCurrentVolume(views, state, cellIndex) +
                                                                 std::min(0.0, views.boundaryFluxesData[cellIndex]));
                const CellIncidentFluxSummary summary = scanCellIncidentFluxes(views, cellIndex);
                limiterScalesData[cellIndex] = (summary.totalOutflow > availableVolume && summary.totalOutflow > 0.0)
                                                   ? (availableVolume / summary.totalOutflow)
                                                   : 1.0;
            }
        });
        scaleEdgeFluxesByDonorLimiter(graph, workspace, workQueue);
        (void)absorbDrainedDonorRoundoffResiduals(graph, state, views, workspace, workQueue);
    }
    return computedFinalVolumes;
}

} // namespace derivean::simulation::surfaceFlow::detail
