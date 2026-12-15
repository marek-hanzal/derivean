#include "surface-flow/fn/ApplySurfaceFlowFluxes.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::surfaceFlow {

SurfaceFlowFluxSummary applyLimitedSurfaceFlowFluxes(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                     double stepDurationSeconds,
                                                     const SurfaceFlowConfiguration& configuration,
                                                     SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();

    workspace.edgeVolumeFluxesCubicMeters.resize(edgeCount);
    workspace.edgeViscousHeatingJoules.assign(edgeCount, 0.0);
    workspace.boundaryVolumeFluxesCubicMeters.assign(cellCount, 0.0);
    workspace.cellOutflowLimiterScales.assign(cellCount, 1.0);
    workspace.nextMobileVolumesCubicMeters.resize(cellCount);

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
    // while strictly scaling down outflows of drying cells. If cascading drying persists past
    // maximumPositivityPasses, a single unconditional inflow-independent pass guarantees V_i >= 0
    // simultaneously for every cell with zero clamping loss (exact < 1e-15 volume conservation).
    constexpr int maximumPositivityPasses = 12;
    bool anyNegativeCell = false;
    for (int pass = 0; pass < maximumPositivityPasses; ++pass) {
        anyNegativeCell = false;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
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
                anyNegativeCell = true;
                const double allowedOutflow = std::max(0.0, currentVolume + totalInflow + boundaryVolume);
                workspace.cellOutflowLimiterScales[cellIndex] = std::clamp(allowedOutflow / totalOutflow, 0.0, 1.0);
            } else {
                workspace.cellOutflowLimiterScales[cellIndex] = 1.0;
            }
        }
        if (!anyNegativeCell) {
            break;
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            const double flux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            const std::uint32_t donor = flux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            workspace.edgeVolumeFluxesCubicMeters[edgeIndex] = flux * workspace.cellOutflowLimiterScales[donor];
        }
    }
    if (anyNegativeCell) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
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
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            const double flux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
            const std::uint32_t donor = flux >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            workspace.edgeVolumeFluxesCubicMeters[edgeIndex] = flux * workspace.cellOutflowLimiterScales[donor];
        }
    }

    double maximumUnitDischarge = 0.0;
    world::CompensatedSum viscousEnergySum{};
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = graph.edges[edgeIndex];
        const double previousDischarge = state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
        const double limitedFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
        const double finalDischarge = limitedFlux / (stepDurationSeconds * edge.edgeLengthMeters);
        state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = finalDischarge;
        maximumUnitDischarge = std::max(maximumUnitDischarge, std::abs(finalDischarge));

        if (configuration.enableViscousHeating && workspace.edgeWetDepthsMeters[edgeIndex] > 0.0 &&
            finalDischarge != 0.0) {
            const double wetDepth = workspace.edgeWetDepthsMeters[edgeIndex];
            const double effectiveDepth = std::max(wetDepth, configuration.minimumMobileDepthMeters);
            const double edgeDensity = workspace.edgeDensitiesKilogramsPerCubicMeter[edgeIndex];
            const double laminarPower = rheology::computeViscousShearHeatingPowerWatts(
                workspace.edgeViscositiesPascalSeconds[edgeIndex], finalDischarge, wetDepth, edge.edgeLengthMeters,
                edge.centerDistanceMeters, configuration.minimumMobileDepthMeters);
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
            const double heatingJoules = std::min(rawHeatingJoules, potentialWorkBound + kineticBound);
            workspace.edgeViscousHeatingJoules[edgeIndex] = heatingJoules;
            world::accumulate(viscousEnergySum, heatingJoules);
        }
    }

    world::CompensatedSum boundaryFluxSum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = graph.cellAreasSquareMeters[cellIndex];
        double netFluxOut = 0.0;
        const std::uint32_t incidenceBegin = graph.cellEdgeOffsets[cellIndex];
        const std::uint32_t incidenceEnd = graph.cellEdgeOffsets[cellIndex + 1U];
        for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
            netFluxOut += static_cast<double>(graph.cellEdgeSigns[incidence]) *
                          workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[incidence]];
        }
        const double boundaryFlux = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
        world::accumulate(boundaryFluxSum, boundaryFlux);
        workspace.nextMobileVolumesCubicMeters[cellIndex] =
            std::max(0.0, state.cells[cellIndex].mobileDepthMeters * area - netFluxOut + boundaryFlux);
    }

    return SurfaceFlowFluxSummary{
        .boundaryVolumeFluxCubicMeters = world::combined(boundaryFluxSum),
        .viscousDissipationEnergyJoules = world::combined(viscousEnergySum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
    };
}

} // namespace derivean::simulation::surfaceFlow
