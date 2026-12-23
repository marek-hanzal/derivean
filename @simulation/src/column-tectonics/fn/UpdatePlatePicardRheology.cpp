#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

PlatePicardEdgeUpdateSummary evaluateAndUpdatePlatePicardRheology(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    std::uint32_t picardIteration, bool isFinalPicardPass, bool useAitkenSecantOnThisPass, bool enableLiveSlabRefresh,
    double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize, std::size_t edgeChunkCount,
    PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    constexpr double preSlabRefreshRelaxationWeight = 0.75;
    constexpr double minimumSignFlipSecantWeight = 0.25;
    constexpr double maximumSignFlipSecantWeight = 0.55;
    constexpr double minimumMonotoneAitkenWeight = 0.50;
    constexpr double maximumMonotoneAitkenWeight = 1.65;

    const std::size_t edgeCount = grid.edges.size();
    computeIntactWeightedCellVorticityPerSecond(grid, workspace.membraneWorkspace.displacementMeters,
                                                workspace.edgeEffectiveYieldFraction,
                                                workspace.intactCellVorticityPerSecond, workQueue, &strainRateGeometry);

    const auto* edgeShearEntries = strainRateGeometry.edgeShearEntries.data();
    const auto* velocityData = workspace.membraneWorkspace.displacementMeters.data();
    const double* vorticityData = workspace.intactCellVorticityPerSecond.data();
    const double baseRelaxationWeight =
        (enableLiveSlabRefresh && picardIteration < 2U) ? preSlabRefreshRelaxationWeight : 1.0;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            double localMaximumLogChange = 0.0;
            double localMaximumTensileStress = 0.0;
            std::uint32_t localShiftedEdgeCount = 0U;
            std::uint32_t localTopologyShiftedEdgeCount = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t firstCell = edge.firstCellIndex;
                const std::uint32_t secondCell = edge.secondCellIndex;
                const double velocityFromFirst =
                    core::computeDotProduct(velocityData[firstCell], edge.outwardTangentFromFirst);
                const double velocityFromSecond =
                    core::computeDotProduct(velocityData[secondCell], edge.outwardTangentFromSecond);
                const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
                workspace.edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

                const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                const double normalStrainRate = std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                const double strainRate = computeKillingInvariantEdgeStrainRateFast(
                    edgeShearEntries[edgeIndex], firstCell, secondCell, velocityData, vorticityData, normalStrainRate);
                workspace.edgeStrainRatePerSecond[edgeIndex] = strainRate;

                const double intactViscosity = workspace.edgeIntactViscosity[edgeIndex];
                const double damagedViscosity = workspace.edgeDamagedViscosity[edgeIndex];
                const double faultFloorViscosity = workspace.edgeFaultFloorViscosity[edgeIndex];
                const double yieldStressPascals = workspace.edgeYieldStressPascals[edgeIndex];
                const double meanSolid = workspace.edgeMeanSolid[edgeIndex];
                const double solidYieldGate = computeSolidYieldGate(meanSolid);
                const double currentViscosity = workspace.edgeEffectiveViscosity[edgeIndex];
                const double currentStabilizationViscosityMeters =
                    computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(workspace, edgeIndex,
                                                                                        stabilizationDurationSeconds);
                const double stabilizedSheetViscosity =
                    currentViscosity + ((meanSolid > 1.0e-4 && workspace.edgeMeanLithosphere[edgeIndex] > 1.0)
                                            ? (currentStabilizationViscosityMeters /
                                               (4.0 * meanSolid * workspace.edgeMeanLithosphere[edgeIndex]))
                                            : 0.0);
                const double actualStressPascals = 2.0 * currentViscosity * meanSolid * strainRate;
                const double stabilizedStressPascals = 2.0 * stabilizedSheetViscosity * meanSolid * strainRate;
                double targetLogViscosity = workspace.edgeLogDamagedViscosity[edgeIndex];
                double plasticStrainRate = 0.0;

                if (solidYieldGate > 0.0 && workspace.edgeMeanBrittle[edgeIndex] > 1.0 && strainRate > 1.0e-22) {
                    const double damagedTrialStressPascals = 2.0 * damagedViscosity * meanSolid * strainRate;
                    if (damagedTrialStressPascals > yieldStressPascals) {
                        const double yieldedViscosity = std::clamp(yieldStressPascals / (2.0 * meanSolid * strainRate),
                                                                   faultFloorViscosity, damagedViscosity);
                        const double yieldedLogViscosity = (yieldedViscosity == faultFloorViscosity)
                                                               ? workspace.edgeLogFaultFloorViscosity[edgeIndex]
                                                               : std::log(std::max(yieldedViscosity, 1.0));
                        targetLogViscosity =
                            workspace.edgeLogDamagedViscosity[edgeIndex] +
                            solidYieldGate * (yieldedLogViscosity - workspace.edgeLogDamagedViscosity[edgeIndex]);
                        // Smooth plastic strain-rate onset over [0.85, 1.0] * yieldStress using stabilized sheet stress
                        // so Kaus stabilization never starves active yielding collision faults.
                        const double onsetRamp = std::clamp((stabilizedStressPascals - 0.85 * yieldStressPascals) /
                                                                std::max(0.15 * yieldStressPascals, 1.0),
                                                            0.0, 1.0);
                        const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
                        if (plasticOnsetWeight > 0.0) {
                            plasticStrainRate = solidYieldGate * plasticOnsetWeight * strainRate *
                                                std::max(0.0, 1.0 - currentViscosity / std::max(intactViscosity, 1.0));
                        }
                    }
                }

                const double currentLogViscosity = workspace.edgeLogEffectiveViscosity[edgeIndex];
                const double residualLog = targetLogViscosity - currentLogViscosity;
                if (residualLog != 0.0) {
                    localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                }

                if (!isFinalPicardPass) {
                    double relaxationWeight = baseRelaxationWeight;
                    if (useAitkenSecantOnThisPass) {
                        const double previousStep = workspace.edgePreviousStepLog[edgeIndex];
                        if (std::abs(previousStep) > 1.0e-9) {
                            const double previousResidual = workspace.edgePreviousResidualLog[edgeIndex];
                            const double deltaResidual = residualLog - previousResidual;
                            if (residualLog * previousResidual < 0.0) {
                                // Sign-flipping yield-cliff edge: exact local secant damping eliminates 2-cycle.
                                relaxationWeight =
                                    std::clamp(std::abs(previousStep) / (std::abs(deltaResidual) + 1.0e-12),
                                               minimumSignFlipSecantWeight, maximumSignFlipSecantWeight);
                            } else if (std::abs(deltaResidual) > 1.0e-6 && deltaResidual * previousStep < 0.0) {
                                // Monotonically contracting fault edge: bounded Aitken/secant extrapolation.
                                relaxationWeight = std::clamp(-previousStep / deltaResidual,
                                                              minimumMonotoneAitkenWeight, maximumMonotoneAitkenWeight);
                            }
                        }
                    }
                    const double nextLogViscosity = std::clamp(currentLogViscosity + relaxationWeight * residualLog,
                                                               workspace.edgeLogFaultFloorViscosity[edgeIndex],
                                                               workspace.edgeLogDamagedViscosity[edgeIndex]);
                    workspace.edgePreviousResidualLog[edgeIndex] = residualLog;
                    workspace.edgePreviousStepLog[edgeIndex] = nextLogViscosity - currentLogViscosity;

                    const double normalStrainFraction =
                        (strainRate > 1.0e-30) ? std::clamp(normalStrainRate / strainRate, 0.0, 1.0) : 1.0;
                    const double targetNormalStrainWeight = normalStrainFraction * normalStrainFraction;
                    const double positiveConvergence = std::max(0.0, edgeConvergence);
                    const double targetTrenchFactor =
                        workspace.edgeSubductionTrenchContrast[edgeIndex] *
                        (positiveConvergence / (positiveConvergence + activeCollisionVelocityScaleMetersPerSecond));
                    const double previousNormalStrainWeight = workspace.edgeNormalStrainWeight[edgeIndex];
                    const double previousTrenchFactor = workspace.edgeConvergentTrenchFactor[edgeIndex];
                    const double stabilizationRelaxation = (picardIteration == 0U) ? 1.0 : 0.5;
                    const double nextNormalStrainWeight =
                        previousNormalStrainWeight +
                        stabilizationRelaxation * (targetNormalStrainWeight - previousNormalStrainWeight);
                    const double nextTrenchFactor =
                        previousTrenchFactor + stabilizationRelaxation * (targetTrenchFactor - previousTrenchFactor);
                    workspace.edgeNormalStrainWeight[edgeIndex] = nextNormalStrainWeight;
                    workspace.edgeConvergentTrenchFactor[edgeIndex] = nextTrenchFactor;

                    const bool stabilizationWeightChanged =
                        (std::abs(nextNormalStrainWeight - previousNormalStrainWeight) > 1.0e-3) ||
                        (std::abs(nextTrenchFactor - previousTrenchFactor) > 1.0e-3);
                    if (nextLogViscosity != currentLogViscosity) {
                        workspace.edgeLogEffectiveViscosity[edgeIndex] = nextLogViscosity;
                        const double updatedViscosity =
                            std::clamp(std::exp(nextLogViscosity), faultFloorViscosity, damagedViscosity);
                        workspace.edgeEffectiveViscosity[edgeIndex] = updatedViscosity;
                        const double yieldedRatio = 1.0 - updatedViscosity / std::max(intactViscosity, 1.0);
                        workspace.edgeEffectiveYieldFraction[edgeIndex] =
                            std::clamp(std::max(workspace.edgeSeedDamage[edgeIndex], yieldedRatio), 0.0,
                                       columnFracture::maximumDamageValue);
                        workspace.edgeViscousStiffness[edgeIndex] =
                            computeEdgeViscousStiffness(workspace, edgeIndex, stabilizationDurationSeconds);
                    } else if (stabilizationWeightChanged) {
                        workspace.edgeViscousStiffness[edgeIndex] =
                            computeEdgeViscousStiffness(workspace, edgeIndex, stabilizationDurationSeconds);
                    }
                    if (std::abs(nextLogViscosity - workspace.edgeLogViscosityAtLastPreconditionerBuild[edgeIndex]) >
                        0.75) {
                        ++localShiftedEdgeCount;
                    }
                    if (std::abs(nextLogViscosity - workspace.edgeLogViscosityAtLastTopologyBuild[edgeIndex]) > 0.75) {
                        ++localTopologyShiftedEdgeCount;
                    }
                } else {
                    workspace.edgePlasticStrainRatePerSecond[edgeIndex] = plasticStrainRate;
                    workspace.edgeEffectiveStressPascals[edgeIndex] = actualStressPascals;
                    const double edgeDivergence = std::max(0.0, -edgeConvergence);
                    if (edgeDivergence > 0.0) {
                        localMaximumTensileStress = std::max(localMaximumTensileStress, actualStressPascals);
                    }
                    const double boundaryWeakness = workspace.edgeEffectiveYieldFraction[edgeIndex];
                    if (edgeDivergence > 0.0 && boundaryWeakness > 0.1) {
                        const double divergenceRatio =
                            edgeDivergence / (edgeDivergence + activeCollisionVelocityScaleMetersPerSecond);
                        workspace.edgeRiftOpeningFactor[edgeIndex] =
                            std::clamp((boundaryWeakness * boundaryWeakness) * divergenceRatio, 0.0, 1.0);
                    } else {
                        workspace.edgeRiftOpeningFactor[edgeIndex] = 0.0;
                    }
                }
            }
            workspace.chunkMaximumLogViscosityChange[chunkIndex] = localMaximumLogChange;
            workspace.chunkMaximumTensileStress[chunkIndex] = localMaximumTensileStress;
            workspace.chunkShiftedEdgeCount[chunkIndex] = localShiftedEdgeCount;
            workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = localTopologyShiftedEdgeCount;
        });

    PlatePicardEdgeUpdateSummary summary{};
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.globalMaximumLogChange =
            std::max(summary.globalMaximumLogChange, workspace.chunkMaximumLogViscosityChange[chunkIndex]);
        summary.shiftedEdgeCount += workspace.chunkShiftedEdgeCount[chunkIndex];
        summary.topologyShiftedEdgeCount += workspace.chunkTopologyShiftedEdgeCount[chunkIndex];
    }
    if (isFinalPicardPass) {
        for (const double value : workspace.chunkMaximumTensileStress) {
            summary.maximumTensileStressPascals = std::max(summary.maximumTensileStressPascals, value);
        }
    }
    return summary;
}

} // namespace derivean::simulation::columnTectonics::detail
