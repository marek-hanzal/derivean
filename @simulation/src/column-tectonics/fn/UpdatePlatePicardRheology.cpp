// Cohesive per-iteration visco-plastic Picard edge rheology and Highway log/exp update (268 lines).
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/fn/PlateRheologyMathBatch.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

struct PicardEdgeTileEntry {
    double edgeConvergenceMetersPerSecond = 0.0;
    double normalStrainRatePerSecond = 0.0;
    double strainRatePerSecond = 0.0;
    double targetLogViscosity = 0.0;
    double directTargetViscosity = 0.0;
    bool hasDirectTargetViscosity = true;
    std::uint8_t logBatchSlot = 0xFFU;
};

} // namespace

PlatePicardEdgeUpdateSummary evaluateAndUpdatePlatePicardRheology(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    std::uint32_t picardIteration, bool isFinalPicardPass, bool useAitkenSecantOnThisPass,
    bool usePreSlabRefreshUnderRelaxation, double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize,
    std::size_t edgeChunkCount, PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue,
    bool freezeStabilizationWeights) {
    constexpr double preSlabRefreshRelaxationWeight = 0.75;

    const std::size_t edgeCount = grid.edges.size();
    computeIntactWeightedCellVelocityGradientsPerSecond(
        grid, workspace.membraneWorkspace.displacementMeters, workspace.edgeEffectiveYieldFraction,
        workspace.intactCellVelocityGradientsPerSecond, workQueue, &strainRateGeometry);

    const auto* edgeShearEntries = strainRateGeometry.edgeShearEntries.data();
    const auto* velocityData = workspace.membraneWorkspace.displacementMeters.data();
    const auto* velocityGradientData = workspace.intactCellVelocityGradientsPerSecond.data();
    const auto* staticEdges = workspace.staticEdgeRheology.data();
    auto* edgeStates = workspace.picardEdgeState.data();
    double* effectiveYieldPointer = workspace.edgeEffectiveYieldFraction.data();
    double* viscousStiffnessPointer = workspace.edgeViscousStiffness.data();
    const double baseRelaxationWeight =
        (usePreSlabRefreshUnderRelaxation && picardIteration < 2U) ? preSlabRefreshRelaxationWeight : 1.0;
    const double stabilizationRelaxation = (picardIteration == 0U) ? 1.0 : 0.5;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            if (isFinalPicardPass) {
                double localMaximumLogChange = 0.0;
                const double localMaximumTensileStress = evaluateFinalPicardEdgeChunk(
                    beginEdge, endEdge, edgeShearEntries, velocityData, velocityGradientData, staticEdges, edgeStates,
                    effectiveYieldPointer, stabilizationDurationSeconds, workspace, localMaximumLogChange);
                workspace.chunkMaximumLogViscosityChange[chunkIndex] = localMaximumLogChange;
                workspace.chunkLogViscosityChangeSquaredSum[chunkIndex] = 0.0;
                workspace.chunkMaximumTensileStress[chunkIndex] = localMaximumTensileStress;
                workspace.chunkShiftedEdgeCount[chunkIndex] = 0U;
                workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = 0U;
                workspace.chunkTopologyRupturedEdgeCount[chunkIndex] = 0U;
                workspace.chunkStabilizationWeightsChanged[chunkIndex] = 0U;
                return;
            }

            constexpr std::size_t tileCapacity = 64U;
            std::array<PicardEdgeTileEntry, tileCapacity> tileEntries{};
            std::array<double, tileCapacity> logInputs{};
            std::array<double, tileCapacity> logOutputs{};
            std::array<double, tileCapacity> exponentialInputs{};
            std::array<double, tileCapacity> exponentialOutputs{};
            std::array<std::size_t, tileCapacity> exponentialEdgeIndices{};

            double localMaximumLogChange = 0.0;
            world::CompensatedSum localResidualLogSquaredSum{};
            std::uint32_t localShiftedEdgeCount = 0U;
            std::uint32_t localTopologyShiftedEdgeCount = 0U;
            std::uint32_t localTopologyRupturedEdgeCount = 0U;
            std::uint8_t localStabilizationWeightsChanged = 0U;

            for (std::size_t tileBegin = beginEdge; tileBegin < endEdge; tileBegin += tileCapacity) {
                const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endEdge);
                const std::size_t tileCount = tileEnd - tileBegin;
                std::size_t logBatchCount = 0U;

                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::size_t edgeIndex = tileBegin + localIndex;
                    const PlateEdgeKinematics kinematics =
                        evaluatePlateEdgeKinematics(edgeShearEntries[edgeIndex], velocityData, velocityGradientData);
                    const auto& staticEdge = staticEdges[edgeIndex];
                    PicardEdgeTileEntry entry{
                        .edgeConvergenceMetersPerSecond = kinematics.edgeConvergenceMetersPerSecond,
                        .normalStrainRatePerSecond = kinematics.normalStrainRatePerSecond,
                        .strainRatePerSecond = kinematics.strainRatePerSecond,
                        .targetLogViscosity = staticEdge.logDamagedViscosity,
                        .directTargetViscosity = staticEdge.damagedViscosityPascalSeconds,
                        .hasDirectTargetViscosity = true,
                        .logBatchSlot = 0xFFU,
                    };
                    if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
                        kinematics.strainRatePerSecond > 1.0e-22) {
                        const double damagedTrialStressPascals = staticEdge.damagedViscosityPascalSeconds *
                                                                 staticEdge.twoMeanSolid *
                                                                 kinematics.strainRatePerSecond;
                        if (damagedTrialStressPascals > staticEdge.yieldStressPascals) {
                            const double yieldedViscosity = std::clamp(
                                staticEdge.yieldStressPascals /
                                    (staticEdge.twoMeanSolid * kinematics.strainRatePerSecond),
                                staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
                            if (yieldedViscosity == staticEdge.faultFloorViscosityPascalSeconds) {
                                entry.directTargetViscosity = yieldedViscosity;
                                entry.hasDirectTargetViscosity = (staticEdge.solidYieldGate >= 1.0);
                                entry.targetLogViscosity =
                                    entry.hasDirectTargetViscosity
                                        ? staticEdge.logFaultFloorViscosity
                                        : (staticEdge.logDamagedViscosity +
                                           staticEdge.solidYieldGate *
                                               (staticEdge.logFaultFloorViscosity - staticEdge.logDamagedViscosity));
                            } else {
                                entry.directTargetViscosity = yieldedViscosity;
                                entry.hasDirectTargetViscosity = (staticEdge.solidYieldGate >= 1.0);
                                entry.logBatchSlot = static_cast<std::uint8_t>(logBatchCount);
                                logInputs[logBatchCount++] = std::max(yieldedViscosity, 1.0);
                            }
                        }
                    }
                    tileEntries[localIndex] = entry;
                }

                if (logBatchCount > 0U) {
                    evaluateNaturalLogBatchHighway(logInputs.data(), logOutputs.data(), logBatchCount);
                }

                std::size_t exponentialBatchCount = 0U;
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::size_t edgeIndex = tileBegin + localIndex;
                    const auto& staticEdge = staticEdges[edgeIndex];
                    auto& edgeState = edgeStates[edgeIndex];
                    const auto& entry = tileEntries[localIndex];

                    double targetLogViscosity = entry.targetLogViscosity;
                    if (entry.logBatchSlot != 0xFFU) {
                        const double yieldedLogViscosity = logOutputs[entry.logBatchSlot];
                        targetLogViscosity =
                            staticEdge.solidYieldGate >= 1.0
                                ? yieldedLogViscosity
                                : (staticEdge.logDamagedViscosity +
                                   staticEdge.solidYieldGate * (yieldedLogViscosity - staticEdge.logDamagedViscosity));
                    }

                    const double currentLogViscosity = edgeState.logEffectiveViscosity;
                    const double residualLog = targetLogViscosity - currentLogViscosity;
                    if (residualLog != 0.0) {
                        localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                        world::accumulate(localResidualLogSquaredSum, residualLog * residualLog);
                    }

                    const double relaxationWeight =
                        useAitkenSecantOnThisPass
                            ? computeEdgeAitkenRelaxationWeight(baseRelaxationWeight, edgeState.previousStepLog,
                                                                edgeState.previousResidualLog, residualLog)
                            : baseRelaxationWeight;
                    const double nextLogViscosity =
                        std::clamp(currentLogViscosity + relaxationWeight * residualLog,
                                   staticEdge.logFaultFloorViscosity, staticEdge.logDamagedViscosity);
                    edgeState.previousResidualLog = residualLog;
                    edgeState.previousStepLog = nextLogViscosity - currentLogViscosity;

                    const StabilizationWeightUpdateResult stabilizationUpdate = updateEdgeStabilizationWeights(
                        staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds,
                        entry.edgeConvergenceMetersPerSecond, entry.normalStrainRatePerSecond,
                        entry.strainRatePerSecond, stabilizationRelaxation, freezeStabilizationWeights);
                    if (stabilizationUpdate.significantStiffnessShift) {
                        localStabilizationWeightsChanged = 1U;
                    }
                    if (nextLogViscosity != currentLogViscosity) {
                        edgeState.logEffectiveViscosity = nextLogViscosity;
                        if (nextLogViscosity == staticEdge.logDamagedViscosity ||
                            nextLogViscosity == staticEdge.logFaultFloorViscosity ||
                            (entry.hasDirectTargetViscosity && relaxationWeight == 1.0 &&
                             nextLogViscosity == targetLogViscosity)) {
                            const double directViscosity =
                                (nextLogViscosity == staticEdge.logDamagedViscosity)
                                    ? staticEdge.damagedViscosityPascalSeconds
                                    : ((nextLogViscosity == staticEdge.logFaultFloorViscosity)
                                           ? staticEdge.faultFloorViscosityPascalSeconds
                                           : entry.directTargetViscosity);
                            commitUpdatedEdgeViscosity(staticEdge, edgeState, directViscosity,
                                                       stabilizationDurationSeconds, effectiveYieldPointer[edgeIndex],
                                                       viscousStiffnessPointer[edgeIndex]);
                        } else {
                            exponentialInputs[exponentialBatchCount] = nextLogViscosity;
                            exponentialEdgeIndices[exponentialBatchCount++] = edgeIndex;
                        }
                    } else if (stabilizationUpdate.weightsAdjusted) {
                        viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
                            staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds);
                    }
                    if (std::abs(nextLogViscosity - edgeState.logViscosityAtLastPreconditionerBuild) > 0.75) {
                        ++localShiftedEdgeCount;
                    }
                    const double topologyLogDifference =
                        std::abs(nextLogViscosity - edgeState.logViscosityAtLastTopologyBuild);
                    if (topologyLogDifference > 0.75) {
                        ++localTopologyShiftedEdgeCount;
                        if (topologyLogDifference > 2.3) {
                            ++localTopologyRupturedEdgeCount;
                        }
                    }
                }

                if (exponentialBatchCount > 0U) {
                    thermodynamics::evaluateExponentialBatchHighway(exponentialInputs.data(), exponentialOutputs.data(),
                                                                    exponentialBatchCount);
                    for (std::size_t batchIndex = 0U; batchIndex < exponentialBatchCount; ++batchIndex) {
                        const std::size_t edgeIndex = exponentialEdgeIndices[batchIndex];
                        const auto& staticEdge = staticEdges[edgeIndex];
                        const double updatedViscosity =
                            std::clamp(exponentialOutputs[batchIndex], staticEdge.faultFloorViscosityPascalSeconds,
                                       staticEdge.damagedViscosityPascalSeconds);
                        commitUpdatedEdgeViscosity(staticEdge, edgeStates[edgeIndex], updatedViscosity,
                                                   stabilizationDurationSeconds, effectiveYieldPointer[edgeIndex],
                                                   viscousStiffnessPointer[edgeIndex]);
                    }
                }
            }
            workspace.chunkMaximumLogViscosityChange[chunkIndex] = localMaximumLogChange;
            workspace.chunkLogViscosityChangeSquaredSum[chunkIndex] = world::combined(localResidualLogSquaredSum);
            workspace.chunkMaximumTensileStress[chunkIndex] = 0.0;
            workspace.chunkShiftedEdgeCount[chunkIndex] = localShiftedEdgeCount;
            workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = localTopologyShiftedEdgeCount;
            workspace.chunkTopologyRupturedEdgeCount[chunkIndex] = localTopologyRupturedEdgeCount;
            workspace.chunkStabilizationWeightsChanged[chunkIndex] = localStabilizationWeightsChanged;
        });

    PlatePicardEdgeUpdateSummary summary{};
    world::CompensatedSum globalResidualLogSquaredSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.globalMaximumLogChange =
            std::max(summary.globalMaximumLogChange, workspace.chunkMaximumLogViscosityChange[chunkIndex]);
        world::accumulate(globalResidualLogSquaredSum, workspace.chunkLogViscosityChangeSquaredSum[chunkIndex]);
        summary.shiftedEdgeCount += workspace.chunkShiftedEdgeCount[chunkIndex];
        summary.topologyShiftedEdgeCount += workspace.chunkTopologyShiftedEdgeCount[chunkIndex];
        summary.topologyRupturedEdgeCount += workspace.chunkTopologyRupturedEdgeCount[chunkIndex];
        if (workspace.chunkStabilizationWeightsChanged[chunkIndex] != 0U) {
            summary.stabilizationWeightsChanged = true;
        }
    }
    if (edgeCount > 0U) {
        summary.rootMeanSquareLogChange =
            std::sqrt(std::max(0.0, world::combined(globalResidualLogSquaredSum)) / static_cast<double>(edgeCount));
    }
    if (isFinalPicardPass) {
        for (const double value : workspace.chunkMaximumTensileStress) {
            summary.maximumTensileStressPascals = std::max(summary.maximumTensileStressPascals, value);
        }
    }
    return summary;
}

} // namespace derivean::simulation::columnTectonics::detail
