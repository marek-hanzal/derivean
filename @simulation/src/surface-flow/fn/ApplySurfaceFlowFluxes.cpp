// Cohesive parallel Flux-Corrected Transport (FCT) & viscous shear heating pass (~275 lines):
// deterministic fixed-chunk positivity limiting, inlined Huppert shear heating, and cell-gather volume updates.
#include "surface-flow/fn/ApplySurfaceFlowFluxes.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double computeInlineLaminarViscousPowerWatts(double dynamicViscosityPascalSeconds,
                                                           double unitDischargeSquareMetersPerSecond,
                                                           double effectiveDepthMeters, double edgeLengthMeters,
                                                           double centerDistanceMeters) noexcept {
    if (!std::isfinite(dynamicViscosityPascalSeconds) || !(dynamicViscosityPascalSeconds > 0.0) ||
        !std::isfinite(unitDischargeSquareMetersPerSecond) || unitDischargeSquareMetersPerSecond == 0.0) {
        return 0.0;
    }
    const double depthCubed = effectiveDepthMeters * effectiveDepthMeters * effectiveDepthMeters;
    const double powerWatts = (3.0 * dynamicViscosityPascalSeconds / depthCubed) *
                              (unitDischargeSquareMetersPerSecond * unitDischargeSquareMetersPerSecond) *
                              edgeLengthMeters * centerDistanceMeters;
    return (std::isfinite(powerWatts) && powerWatts > 0.0) ? powerWatts : 0.0;
}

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

SurfaceFlowFluxSummary applyLimitedSurfaceFlowFluxes(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                     double stepDurationSeconds,
                                                     const SurfaceFlowConfiguration& configuration,
                                                     SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();
    const std::size_t cellChunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const std::size_t edgeChunkCount = (edgeCount + parallelEdgeChunkSize - 1U) / parallelEdgeChunkSize;

    workspace.edgeVolumeFluxesCubicMeters.resize(edgeCount);
    workspace.edgeViscousHeatingJoules.resize(edgeCount);
    workspace.boundaryVolumeFluxesCubicMeters.resize(cellCount);
    workspace.cellOutflowLimiterScales.resize(cellCount);
    workspace.nextMobileVolumesCubicMeters.resize(cellCount);
    workspace.chunkFlags.resize(cellChunkCount);

    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            if (!(workspace.edgeWetDepthsMeters[edgeIndex] > 0.0)) {
                workspace.edgeVolumeFluxesCubicMeters[edgeIndex] = 0.0;
                continue;
            }
            const double nextFirstHead =
                workspace.initialHeadsMeters[edge.firstCellIndex] + workspace.deltaDepthMeters[edge.firstCellIndex];
            const double nextSecondHead =
                workspace.initialHeadsMeters[edge.secondCellIndex] + workspace.deltaDepthMeters[edge.secondCellIndex];
            const double rawDischarge =
                workspace.edgeDragFactors[edgeIndex] * state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] -
                workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] *
                    ((nextSecondHead - nextFirstHead) / edge.centerDistanceMeters);
            workspace.edgeVolumeFluxesCubicMeters[edgeIndex] =
                stepDurationSeconds * edge.edgeLengthMeters * rawDischarge;
        }
    });

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double currentVolume = cell.mobileDepthMeters * area;
            double boundaryVolume = 0.0;
            if (cell.boundaryRelaxationRatePerSecond > 0.0 &&
                (cell.mobileDepthMeters > 0.0 || cell.boundaryPrescribedHeadMeters > cell.bedElevationMeters)) {
                const double nextHead = workspace.initialHeadsMeters[cellIndex] + workspace.deltaDepthMeters[cellIndex];
                boundaryVolume =
                    std::max(-currentVolume, -area * stepDurationSeconds * cell.boundaryRelaxationRatePerSecond *
                                                 (nextHead - cell.boundaryPrescribedHeadMeters));
            }
            workspace.boundaryVolumeFluxesCubicMeters[cellIndex] = boundaryVolume;
        }
    });

    // Net-volume Flux-Corrected Transport (FCT) positivity check: preserves exact M-matrix implicit
    // multi-cell transport (e.g. 1 Myr Deep-Time basin leveling) untouched whenever nextVolume >= 0,
    // while strictly scaling down outflows of drying cells.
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

    workspace.chunkPartialSums.resize(edgeChunkCount);
    workspace.chunkMaximumValues.resize(edgeChunkCount);
    const double safeMinimumDepth =
        (std::isfinite(configuration.minimumMobileDepthMeters) && configuration.minimumMobileDepthMeters > 0.0)
            ? configuration.minimumMobileDepthMeters
            : 1.0e-3;

    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        double chunkMaximumDischarge = 0.0;
        world::CompensatedSum chunkViscousSum{};
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            const double previousDischarge = state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
            const double limitedFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            const double finalDischarge = limitedFlux / (stepDurationSeconds * edge.edgeLengthMeters);
            state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = finalDischarge;
            chunkMaximumDischarge = std::max(chunkMaximumDischarge, std::abs(finalDischarge));

            double heatingJoules = 0.0;
            if (configuration.enableViscousHeating && workspace.edgeWetDepthsMeters[edgeIndex] > 0.0 &&
                finalDischarge != 0.0) {
                const double wetDepth = workspace.edgeWetDepthsMeters[edgeIndex];
                const double effectiveDepth = std::max(wetDepth, safeMinimumDepth);
                const double edgeDensity = workspace.edgeDensitiesKilogramsPerCubicMeter[edgeIndex];
                const double laminarPower = computeInlineLaminarViscousPowerWatts(
                    workspace.edgeViscositiesPascalSeconds[edgeIndex], finalDischarge, effectiveDepth,
                    edge.edgeLengthMeters, edge.centerDistanceMeters);
                const double turbulentPower = edgeDensity * configuration.turbulentDragCoefficient *
                                              (std::abs(finalDischarge) * finalDischarge * finalDischarge /
                                               (effectiveDepth * effectiveDepth * effectiveDepth)) *
                                              edge.edgeLengthMeters * edge.centerDistanceMeters;
                const double rawHeatingJoules = (laminarPower + turbulentPower) * stepDurationSeconds;
                // First-law mechanical work bound prevents spurious thin-film 1/h^3 heating when an edge dries.
                const auto& first = state.cells[edge.firstCellIndex];
                const auto& second = state.cells[edge.secondCellIndex];
                const double edgeGravity =
                    0.5 * (first.gravityMetersPerSecondSquared + second.gravityMetersPerSecondSquared);
                const double headDrop = std::abs(workspace.initialHeadsMeters[edge.firstCellIndex] -
                                                 workspace.initialHeadsMeters[edge.secondCellIndex]);
                const double potentialWorkBound = edgeDensity * edgeGravity * std::abs(limitedFlux) * headDrop;
                const double previousVelocity = previousDischarge / effectiveDepth;
                const double maximumPhysicalSpeedSquared =
                    4.0 * edgeGravity * std::max({first.mobileDepthMeters, second.mobileDepthMeters, headDrop, 0.1});
                const double kineticBound = 0.5 * edgeDensity * wetDepth * edge.edgeLengthMeters *
                                            edge.centerDistanceMeters *
                                            std::min(previousVelocity * previousVelocity, maximumPhysicalSpeedSquared);
                heatingJoules = std::min(rawHeatingJoules, potentialWorkBound + kineticBound);
                world::accumulate(chunkViscousSum, heatingJoules);
            }
            workspace.edgeViscousHeatingJoules[edgeIndex] = heatingJoules;
        }
        workspace.chunkMaximumValues[chunkIndex] = chunkMaximumDischarge;
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkViscousSum);
    });

    double maximumUnitDischarge = 0.0;
    world::CompensatedSum viscousEnergySum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        maximumUnitDischarge = std::max(maximumUnitDischarge, workspace.chunkMaximumValues[chunkIndex]);
        world::accumulate(viscousEnergySum, workspace.chunkPartialSums[chunkIndex]);
    }

    workspace.chunkPartialSums.resize(cellChunkCount);
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkBoundaryFlux{};
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double area = graph.cellAreasSquareMeters[cellIndex];
            double netFluxOut = 0.0;
            const std::uint32_t incidenceBegin = graph.cellEdgeOffsets[cellIndex];
            const std::uint32_t incidenceEnd = graph.cellEdgeOffsets[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                netFluxOut += static_cast<double>(graph.cellEdgeSigns[incidence]) *
                              workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[incidence]];
            }
            const double boundaryFlux = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            world::accumulate(chunkBoundaryFlux, boundaryFlux);
            workspace.nextMobileVolumesCubicMeters[cellIndex] =
                std::max(0.0, state.cells[cellIndex].mobileDepthMeters * area - netFluxOut + boundaryFlux);
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryFlux);
    });

    world::CompensatedSum boundaryFluxSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(boundaryFluxSum, workspace.chunkPartialSums[chunkIndex]);
    }

    return SurfaceFlowFluxSummary{
        .boundaryVolumeFluxCubicMeters = world::combined(boundaryFluxSum),
        .viscousDissipationEnergyJoules = world::combined(viscousEnergySum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
    };
}

} // namespace derivean::simulation::surfaceFlow
