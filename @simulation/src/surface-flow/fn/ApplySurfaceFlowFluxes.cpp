#include "surface-flow/fn/ApplySurfaceFlowFluxes.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/LimitSurfaceFlowFluxes.hpp"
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
    const double freeSurfaceImplicitnessTheta = std::isfinite(configuration.freeSurfaceImplicitnessTheta)
                                                    ? std::clamp(configuration.freeSurfaceImplicitnessTheta, 0.5, 1.0)
                                                    : 1.0;

    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            if (!(workspace.edgeWetDepthsMeters[edgeIndex] > 0.0)) {
                workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] = 0.0;
                workspace.edgeVolumeFluxesCubicMeters[edgeIndex] = 0.0;
                continue;
            }
            const double previousDischarge = state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
            const double weightedFirstHead =
                workspace.initialHeadsMeters[edge.firstCellIndex] +
                freeSurfaceImplicitnessTheta * workspace.deltaDepthMeters[edge.firstCellIndex];
            const double weightedSecondHead =
                workspace.initialHeadsMeters[edge.secondCellIndex] +
                freeSurfaceImplicitnessTheta * workspace.deltaDepthMeters[edge.secondCellIndex];
            const double rawNextDischarge = workspace.edgeDragFactors[edgeIndex] * previousDischarge -
                                            workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] *
                                                ((weightedSecondHead - weightedFirstHead) / edge.centerDistanceMeters);
            workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] = rawNextDischarge;
            const double fluxDischarge = freeSurfaceImplicitnessTheta < 1.0
                                             ? (freeSurfaceImplicitnessTheta * rawNextDischarge +
                                                (1.0 - freeSurfaceImplicitnessTheta) * previousDischarge)
                                             : rawNextDischarge;
            workspace.edgeVolumeFluxesCubicMeters[edgeIndex] =
                stepDurationSeconds * edge.edgeLengthMeters * fluxDischarge;
        }
    });

    const bool useCellStructureOfArrays =
        workspace.cellStructureOfArrays.valid && workspace.cellStructureOfArrays.mobileDepthMeters.size() == cellCount;
    const double* cellAreasData = graph.cellAreasSquareMeters.data();
    const double* cachedMobileDepths =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.mobileDepthMeters.data() : nullptr;
    const double* cachedBedElevations =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.bedElevationMeters.data() : nullptr;
    const double* cachedGravities =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.gravityMetersPerSecondSquared.data() : nullptr;
    const double* cachedBoundaryRelaxations =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.boundaryRelaxationRatePerSecond.data() : nullptr;
    const double* cachedBoundaryHeads =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.boundaryPrescribedHeadMeters.data() : nullptr;

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double area = cellAreasData[cellIndex];
            const double mobileDepth =
                useCellStructureOfArrays ? cachedMobileDepths[cellIndex] : state.cells[cellIndex].mobileDepthMeters;
            const double relaxationRate = useCellStructureOfArrays
                                              ? cachedBoundaryRelaxations[cellIndex]
                                              : state.cells[cellIndex].boundaryRelaxationRatePerSecond;
            double boundaryVolume = 0.0;
            if (relaxationRate > 0.0) {
                const double prescribedHead = useCellStructureOfArrays
                                                  ? cachedBoundaryHeads[cellIndex]
                                                  : state.cells[cellIndex].boundaryPrescribedHeadMeters;
                const double bedElevation = useCellStructureOfArrays ? cachedBedElevations[cellIndex]
                                                                     : state.cells[cellIndex].bedElevationMeters;
                if (mobileDepth > 0.0 || prescribedHead > bedElevation) {
                    const double currentVolume = mobileDepth * area;
                    const double nextHead =
                        workspace.initialHeadsMeters[cellIndex] + workspace.deltaDepthMeters[cellIndex];
                    boundaryVolume = std::max(-currentVolume, -area * stepDurationSeconds * relaxationRate *
                                                                  (nextHead - prescribedHead));
                }
            }
            workspace.boundaryVolumeFluxesCubicMeters[cellIndex] = boundaryVolume;
        }
    });

    const bool volumesAlreadyComputed = detail::applySurfaceFlowPositivityLimiter(graph, state, workspace, workQueue);

    if (!volumesAlreadyComputed) {
        workspace.chunkPartialSums.resize(cellChunkCount);
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            world::CompensatedSum chunkBoundaryFlux{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double area = cellAreasData[cellIndex];
                double netFluxOut = 0.0;
                for (std::uint32_t incidence = graph.cellEdgeOffsets[cellIndex];
                     incidence < graph.cellEdgeOffsets[cellIndex + 1U]; ++incidence) {
                    netFluxOut += static_cast<double>(graph.cellEdgeSigns[incidence]) *
                                  workspace.edgeVolumeFluxesCubicMeters[graph.cellEdgeIndices[incidence]];
                }
                const double boundaryFlux = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
                world::accumulate(chunkBoundaryFlux, boundaryFlux);
                const double initialVolume = (useCellStructureOfArrays ? cachedMobileDepths[cellIndex]
                                                                       : state.cells[cellIndex].mobileDepthMeters) *
                                             area;
                workspace.nextMobileVolumesCubicMeters[cellIndex] = detail::snapDrainedVolumeRoundoffDust(
                    initialVolume - netFluxOut + boundaryFlux, initialVolume, std::max(0.0, netFluxOut));
            }
            workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryFlux);
        });
    }

    world::CompensatedSum boundaryFluxSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(boundaryFluxSum, workspace.chunkPartialSums[chunkIndex]);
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
            double finalDischarge = 0.0;
            if (freeSurfaceImplicitnessTheta == 1.0) {
                finalDischarge = limitedFlux / (stepDurationSeconds * edge.edgeLengthMeters);
            } else if (workspace.edgeWetDepthsMeters[edgeIndex] > 0.0) {
                const double rawNextDischarge = workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex];
                const double rawFlux = stepDurationSeconds * edge.edgeLengthMeters *
                                       (freeSurfaceImplicitnessTheta * rawNextDischarge +
                                        (1.0 - freeSurfaceImplicitnessTheta) * previousDischarge);
                const double limiterScale = (limitedFlux == rawFlux || !(std::abs(rawFlux) > 1.0e-30))
                                                ? 1.0
                                                : std::clamp(limitedFlux / rawFlux, 0.0, 1.0);
                finalDischarge = rawNextDischarge * limiterScale;
            }
            state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = finalDischarge;
            chunkMaximumDischarge = std::max(chunkMaximumDischarge, std::abs(finalDischarge));

            double heatingJoules = 0.0;
            const bool hasRecipientMobileVolume = workspace.nextMobileVolumesCubicMeters[edge.firstCellIndex] > 0.0 ||
                                                  workspace.nextMobileVolumesCubicMeters[edge.secondCellIndex] > 0.0;
            if (configuration.enableViscousHeating && workspace.edgeWetDepthsMeters[edgeIndex] > 0.0 &&
                finalDischarge != 0.0 && hasRecipientMobileVolume) {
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
                const double firstGravity = useCellStructureOfArrays
                                                ? cachedGravities[edge.firstCellIndex]
                                                : state.cells[edge.firstCellIndex].gravityMetersPerSecondSquared;
                const double secondGravity = useCellStructureOfArrays
                                                 ? cachedGravities[edge.secondCellIndex]
                                                 : state.cells[edge.secondCellIndex].gravityMetersPerSecondSquared;
                const double firstDepth = useCellStructureOfArrays ? cachedMobileDepths[edge.firstCellIndex]
                                                                   : state.cells[edge.firstCellIndex].mobileDepthMeters;
                const double secondDepth = useCellStructureOfArrays
                                               ? cachedMobileDepths[edge.secondCellIndex]
                                               : state.cells[edge.secondCellIndex].mobileDepthMeters;
                const double edgeGravity = 0.5 * (firstGravity + secondGravity);
                const double headDrop = std::abs(workspace.initialHeadsMeters[edge.firstCellIndex] -
                                                 workspace.initialHeadsMeters[edge.secondCellIndex]);
                const double potentialWorkBound = edgeDensity * edgeGravity * std::abs(limitedFlux) * headDrop;
                const double previousVelocity = previousDischarge / effectiveDepth;
                const double maximumPhysicalSpeedSquared =
                    4.0 * edgeGravity * std::max({firstDepth, secondDepth, headDrop, 0.1});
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

    return SurfaceFlowFluxSummary{
        .boundaryVolumeFluxCubicMeters = world::combined(boundaryFluxSum),
        .viscousDissipationEnergyJoules = world::combined(viscousEnergySum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
    };
}

} // namespace derivean::simulation::surfaceFlow
