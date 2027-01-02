// Cohesive per-iteration visco-plastic Picard edge rheology with safeguarded Anderson Acceleration AA(4) and
// deterministic chunked Gram reductions (433 lines).
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/fn/PlateAndersonAcceleration.hpp"
#include "column-tectonics/fn/PlateRheologyMathBatch.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {
namespace {

constexpr std::uint8_t edgeFlagHasDirectTargetViscosity = 1U;
constexpr std::uint8_t edgeFlagStabilizationWeightsAdjusted = 2U;

} // namespace

PlatePicardEdgeUpdateSummary evaluateAndUpdatePlatePicardRheology(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    std::uint32_t picardIteration, bool isFinalPicardPass, bool enableAndersonAccelerationOnThisPass,
    bool usePreSlabRefreshUnderRelaxation, double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize,
    std::size_t edgeChunkCount, PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue,
    bool freezeStabilizationWeights) {
    constexpr double preSlabRefreshRelaxationWeight = 0.75;
    constexpr std::size_t tileCapacity = 64U;
    constexpr std::size_t historyCapacity = PlateVelocityWorkspace::andersonHistoryCapacity;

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
    const bool runAndersonExtrapolation =
        !isFinalPicardPass && enableAndersonAccelerationOnThisPass && workspace.andersonHasPrevious;

    const auto computeEdgeAitkenWeight = [baseRelaxationWeight, picardIteration](
                                             double residualLog, const PicardPlateEdgeState& state) noexcept -> double {
        constexpr double minimumSignFlipSecantWeight = 0.25;
        constexpr double maximumSignFlipSecantWeight = 0.55;
        constexpr double minimumMonotoneAitkenWeight = 0.50;
        constexpr double maximumMonotoneAitkenWeight = 1.65;
        if (picardIteration == 0U || !(std::abs(state.previousStepLog) > 1.0e-9)) {
            return baseRelaxationWeight;
        }
        const double deltaResidual = residualLog - state.previousResidualLog;
        if (residualLog * state.previousResidualLog < 0.0) {
            return std::clamp(std::abs(state.previousStepLog) / (std::abs(deltaResidual) + 1.0e-12),
                              minimumSignFlipSecantWeight, maximumSignFlipSecantWeight);
        }
        if (std::abs(deltaResidual) > 1.0e-6 && deltaResidual * state.previousStepLog < 0.0) {
            return std::clamp(-state.previousStepLog / deltaResidual, minimumMonotoneAitkenWeight,
                              maximumMonotoneAitkenWeight);
        }
        return baseRelaxationWeight;
    };

    std::array<std::size_t, historyCapacity> activeSlots{};
    std::size_t candidateHistoryCount = 0U;
    std::size_t newestSlot = 0U;
    std::size_t gramTermCount = 0U;
    if (runAndersonExtrapolation) {
        newestSlot = workspace.andersonNextSlot;
        candidateHistoryCount = std::min(workspace.andersonHistoryCount + 1U, historyCapacity);
        const std::size_t priorKeepCount = candidateHistoryCount - 1U;
        const std::size_t oldestSlot = (newestSlot + historyCapacity - priorKeepCount) % historyCapacity;
        for (std::size_t index = 0U; index < priorKeepCount; ++index) {
            activeSlots[index] = (oldestSlot + index) % historyCapacity;
        }
        activeSlots[priorKeepCount] = newestSlot;
        gramTermCount = (candidateHistoryCount * (candidateHistoryCount + 1U)) / 2U + candidateHistoryCount + 1U;
    }

    double* targetLogBuffer = workspace.andersonTargetLogViscosity.data();
    double* directTargetBuffer = workspace.andersonDirectTargetViscosity.data();
    std::uint8_t* edgeFlagsBuffer = workspace.andersonEdgeFlags.data();
    double* previousIterateLog = workspace.andersonPreviousIterateLog.data();
    double* previousResidualLog = workspace.andersonPreviousResidualLog.data();
    double* newestDeltaIterateBuffer =
        runAndersonExtrapolation ? workspace.andersonDeltaIterates[newestSlot].data() : nullptr;
    double* newestDeltaResidualBuffer =
        runAndersonExtrapolation ? workspace.andersonDeltaResiduals[newestSlot].data() : nullptr;
    std::array<const double*, historyCapacity> activeDeltaIteratePointers{};
    std::array<const double*, historyCapacity> activeDeltaResidualPointers{};
    if (runAndersonExtrapolation) {
        for (std::size_t slotIndex = 0U; slotIndex < candidateHistoryCount; ++slotIndex) {
            const std::size_t slot = activeSlots[slotIndex];
            activeDeltaIteratePointers[slotIndex] = workspace.andersonDeltaIterates[slot].data();
            activeDeltaResidualPointers[slotIndex] = workspace.andersonDeltaResiduals[slot].data();
        }
    }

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
                workspace.chunkUnconvergedEdgeCount[chunkIndex] = 0U;
                workspace.chunkMaximumTensileStress[chunkIndex] = localMaximumTensileStress;
                workspace.chunkShiftedEdgeCount[chunkIndex] = 0U;
                workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = 0U;
                workspace.chunkTopologyRupturedEdgeCount[chunkIndex] = 0U;
                workspace.chunkStabilizationShiftedEdgeCount[chunkIndex] = 0U;
                return;
            }

            std::array<PicardEdgeTileEntry, tileCapacity> tileEntries{};
            std::array<double, tileCapacity> logInputs{};
            std::array<double, tileCapacity> logOutputs{};
            std::array<double, tileCapacity> exponentialInputs{};
            std::array<double, tileCapacity> exponentialOutputs{};
            std::array<std::size_t, tileCapacity> exponentialEdgeIndices{};
            std::array<world::CompensatedSum, PlateVelocityWorkspace::maximumAndersonGramTerms> localGramSums{};

            double localMaximumLogChange = 0.0;
            world::CompensatedSum localResidualLogSquaredSum{};
            std::uint32_t localUnconvergedEdgeCount = 0U;
            std::uint32_t localShiftedEdgeCount = 0U;
            std::uint32_t localTopologyShiftedEdgeCount = 0U;
            std::uint32_t localTopologyRupturedEdgeCount = 0U;
            std::uint32_t localStabilizationShiftedEdgeCount = 0U;

            for (std::size_t tileBegin = beginEdge; tileBegin < endEdge; tileBegin += tileCapacity) {
                const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endEdge);
                const std::size_t tileCount = tileEnd - tileBegin;
                std::size_t logBatchCount = 0U;
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::size_t edgeIndex = tileBegin + localIndex;
                    const PlateEdgeKinematics kinematics =
                        evaluatePlateEdgeKinematics(edgeShearEntries[edgeIndex], velocityData, velocityGradientData);
                    tileEntries[localIndex] = evaluateEdgeTargetTileEntry(kinematics, staticEdges[edgeIndex],
                                                                          logInputs.data(), logBatchCount);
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
                        const double absoluteResidualLog = std::abs(residualLog);
                        localMaximumLogChange = std::max(localMaximumLogChange, absoluteResidualLog);
                        world::accumulate(localResidualLogSquaredSum, residualLog * residualLog);
                        constexpr double unconvergedEdgeLogResidualThreshold = 0.15;
                        if (absoluteResidualLog > unconvergedEdgeLogResidualThreshold) {
                            ++localUnconvergedEdgeCount;
                        }
                    }

                    const StabilizationWeightUpdateResult stabilizationUpdate = updateEdgeStabilizationWeights(
                        staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds,
                        entry.edgeConvergenceMetersPerSecond, entry.normalStrainRatePerSecond,
                        entry.strainRatePerSecond, stabilizationRelaxation, freezeStabilizationWeights);
                    if (stabilizationUpdate.significantStiffnessShift) {
                        ++localStabilizationShiftedEdgeCount;
                    }

                    if (runAndersonExtrapolation) {
                        targetLogBuffer[edgeIndex] = targetLogViscosity;
                        directTargetBuffer[edgeIndex] = entry.directTargetViscosity;
                        edgeFlagsBuffer[edgeIndex] = static_cast<std::uint8_t>(
                            (entry.hasDirectTargetViscosity ? edgeFlagHasDirectTargetViscosity : 0U) |
                            (stabilizationUpdate.weightsAdjusted ? edgeFlagStabilizationWeightsAdjusted : 0U));
                        const double newestDeltaIterate = currentLogViscosity - previousIterateLog[edgeIndex];
                        const double newestDeltaResidual = residualLog - previousResidualLog[edgeIndex];
                        newestDeltaIterateBuffer[edgeIndex] = newestDeltaIterate;
                        newestDeltaResidualBuffer[edgeIndex] = newestDeltaResidual;
                        // Exclude clamped yield-kink edges with zero iterate movement so non-differentiable kinks
                        // never hijack the 4x4 Anderson Gram least-squares system.
                        if (std::abs(newestDeltaIterate) > 1.0e-6) {
                            std::array<double, historyCapacity> edgeDeltaResiduals{};
                            for (std::size_t slotIndex = 0U; slotIndex < candidateHistoryCount; ++slotIndex) {
                                edgeDeltaResiduals[slotIndex] = activeDeltaResidualPointers[slotIndex][edgeIndex];
                            }
                            std::size_t upperCursor = 0U;
                            const std::size_t rightHandSideBase =
                                (candidateHistoryCount * (candidateHistoryCount + 1U)) / 2U;
                            for (std::size_t row = 0U; row < candidateHistoryCount; ++row) {
                                const double deltaRow = edgeDeltaResiduals[row];
                                if (deltaRow == 0.0) {
                                    upperCursor += (candidateHistoryCount - row);
                                    continue;
                                }
                                for (std::size_t column = row; column < candidateHistoryCount; ++column) {
                                    const double deltaColumn = edgeDeltaResiduals[column];
                                    if (deltaColumn != 0.0) {
                                        world::accumulate(localGramSums[upperCursor], deltaRow * deltaColumn);
                                    }
                                    ++upperCursor;
                                }
                                if (residualLog != 0.0) {
                                    world::accumulate(localGramSums[rightHandSideBase + row], deltaRow * residualLog);
                                }
                            }
                            if (residualLog != 0.0) {
                                world::accumulate(localGramSums[rightHandSideBase + candidateHistoryCount],
                                                  residualLog * residualLog);
                            }
                        }
                        continue;
                    }

                    if (enableAndersonAccelerationOnThisPass) {
                        previousIterateLog[edgeIndex] = currentLogViscosity;
                        previousResidualLog[edgeIndex] = residualLog;
                    }
                    const double relaxationWeight = enableAndersonAccelerationOnThisPass
                                                        ? computeEdgeAitkenWeight(residualLog, edgeState)
                                                        : baseRelaxationWeight;
                    const double nextLogViscosity =
                        std::clamp(currentLogViscosity + relaxationWeight * residualLog,
                                   staticEdge.logFaultFloorViscosity, staticEdge.logDamagedViscosity);
                    edgeState.previousResidualLog = residualLog;
                    edgeState.previousStepLog = nextLogViscosity - currentLogViscosity;
                    commitEdgeNextLogViscosity(
                        edgeIndex, currentLogViscosity, targetLogViscosity, nextLogViscosity,
                        entry.directTargetViscosity, entry.hasDirectTargetViscosity && (relaxationWeight == 1.0),
                        stabilizationUpdate.weightsAdjusted, stabilizationDurationSeconds, staticEdge, edgeState,
                        effectiveYieldPointer, viscousStiffnessPointer, exponentialInputs.data(),
                        exponentialEdgeIndices.data(), exponentialBatchCount, localShiftedEdgeCount,
                        localTopologyShiftedEdgeCount, localTopologyRupturedEdgeCount);
                }

                if (!runAndersonExtrapolation) {
                    flushExponentialViscosityTile(exponentialBatchCount, exponentialInputs.data(),
                                                  exponentialOutputs.data(), exponentialEdgeIndices.data(), staticEdges,
                                                  edgeStates, stabilizationDurationSeconds, effectiveYieldPointer,
                                                  viscousStiffnessPointer);
                }
            }

            workspace.chunkMaximumLogViscosityChange[chunkIndex] = localMaximumLogChange;
            workspace.chunkLogViscosityChangeSquaredSum[chunkIndex] = world::combined(localResidualLogSquaredSum);
            workspace.chunkUnconvergedEdgeCount[chunkIndex] = localUnconvergedEdgeCount;
            workspace.chunkMaximumTensileStress[chunkIndex] = 0.0;
            workspace.chunkStabilizationShiftedEdgeCount[chunkIndex] = localStabilizationShiftedEdgeCount;
            if (runAndersonExtrapolation) {
                for (std::size_t termIndex = 0U; termIndex < gramTermCount; ++termIndex) {
                    workspace.chunkAndersonGramScratch[termIndex * edgeChunkCount + chunkIndex] =
                        world::combined(localGramSums[termIndex]);
                }
            } else {
                workspace.chunkShiftedEdgeCount[chunkIndex] = localShiftedEdgeCount;
                workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = localTopologyShiftedEdgeCount;
                workspace.chunkTopologyRupturedEdgeCount[chunkIndex] = localTopologyRupturedEdgeCount;
            }
        });

    PlatePicardEdgeUpdateSummary summary{};
    std::size_t totalStabilizationShiftedEdgeCount = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.globalMaximumLogChange =
            std::max(summary.globalMaximumLogChange, workspace.chunkMaximumLogViscosityChange[chunkIndex]);
        summary.unconvergedEdgeCount += workspace.chunkUnconvergedEdgeCount[chunkIndex];
        totalStabilizationShiftedEdgeCount += workspace.chunkStabilizationShiftedEdgeCount[chunkIndex];
    }
    const double globalResidualNormSquared =
        std::max(0.0, planetColumns::sumDeterministicChunkTotals(workspace.chunkLogViscosityChangeSquaredSum));

    if (runAndersonExtrapolation) {
        const bool residualExploded =
            (workspace.andersonPreviousResidualNormSquared > 1.0e-12) &&
            (globalResidualNormSquared > 2.25 * workspace.andersonPreviousResidualNormSquared);
        AndersonExtrapolationSolution extrapolation{};
        const double explosionDampingFactor = residualExploded ? 0.65 : 1.0;
        if (residualExploded) {
            workspace.andersonHistoryCount = 0U;
            workspace.andersonNextSlot = 0U;
        } else {
            std::array<std::array<double, historyCapacity>, historyCapacity> gramMatrix{};
            std::array<double, historyCapacity> gramRightHandSide{};
            std::size_t upperCursor = 0U;
            const std::size_t rightHandSideBase = (candidateHistoryCount * (candidateHistoryCount + 1U)) / 2U;
            for (std::size_t row = 0U; row < candidateHistoryCount; ++row) {
                for (std::size_t column = row; column < candidateHistoryCount; ++column) {
                    const std::span<const double> chunkSpan(
                        workspace.chunkAndersonGramScratch.data() + upperCursor * edgeChunkCount, edgeChunkCount);
                    const double innerProduct = planetColumns::sumDeterministicChunkTotals(chunkSpan);
                    gramMatrix[row][column] = innerProduct;
                    gramMatrix[column][row] = innerProduct;
                    ++upperCursor;
                }
                const std::span<const double> rightChunkSpan(workspace.chunkAndersonGramScratch.data() +
                                                                 (rightHandSideBase + row) * edgeChunkCount,
                                                             edgeChunkCount);
                gramRightHandSide[row] = planetColumns::sumDeterministicChunkTotals(rightChunkSpan);
            }
            const std::span<const double> activeResidualSpan(workspace.chunkAndersonGramScratch.data() +
                                                                 (rightHandSideBase + candidateHistoryCount) *
                                                                     edgeChunkCount,
                                                             edgeChunkCount);
            const double activeResidualNormSquared =
                std::max(0.0, planetColumns::sumDeterministicChunkTotals(activeResidualSpan));
            extrapolation = solveAndersonAccelerationWeights(candidateHistoryCount, gramMatrix, gramRightHandSide,
                                                             activeResidualNormSquared);
            workspace.andersonHistoryCount = candidateHistoryCount;
            workspace.andersonNextSlot = (newestSlot + 1U) % historyCapacity;
        }
        workspace.andersonPreviousResidualNormSquared = globalResidualNormSquared;

        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                std::array<double, tileCapacity> exponentialInputs{};
                std::array<double, tileCapacity> exponentialOutputs{};
                std::array<std::size_t, tileCapacity> exponentialEdgeIndices{};
                std::uint32_t localShiftedEdgeCount = 0U;
                std::uint32_t localTopologyShiftedEdgeCount = 0U;
                std::uint32_t localTopologyRupturedEdgeCount = 0U;

                for (std::size_t tileBegin = beginEdge; tileBegin < endEdge; tileBegin += tileCapacity) {
                    const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endEdge);
                    std::size_t exponentialBatchCount = 0U;
                    for (std::size_t edgeIndex = tileBegin; edgeIndex < tileEnd; ++edgeIndex) {
                        const auto& staticEdge = staticEdges[edgeIndex];
                        auto& edgeState = edgeStates[edgeIndex];
                        const double currentLogViscosity = edgeState.logEffectiveViscosity;
                        const double targetLogViscosity = targetLogBuffer[edgeIndex];
                        const double residualLog = targetLogViscosity - currentLogViscosity;
                        previousIterateLog[edgeIndex] = currentLogViscosity;
                        previousResidualLog[edgeIndex] = residualLog;

                        const double edgeAitkenWeight =
                            explosionDampingFactor * computeEdgeAitkenWeight(residualLog, edgeState);
                        double stepDelta = edgeAitkenWeight * residualLog;
                        if (extrapolation.accepted) {
                            double combinedIterateShift = 0.0;
                            double combinedResidual = residualLog;
                            for (std::size_t slotIndex = 0U; slotIndex < candidateHistoryCount; ++slotIndex) {
                                const double weight = extrapolation.weights[slotIndex];
                                combinedIterateShift -= weight * activeDeltaIteratePointers[slotIndex][edgeIndex];
                                combinedResidual -= weight * activeDeltaResidualPointers[slotIndex][edgeIndex];
                            }
                            const double andersonStep = combinedIterateShift + edgeAitkenWeight * combinedResidual;
                            const bool localTwoCycleSignFlip = (residualLog * edgeState.previousResidualLog) < 0.0;
                            if (localTwoCycleSignFlip) {
                                // Keep sign-flipping chattering edges strictly damped on their 1D secant interval.
                                stepDelta = edgeAitkenWeight * residualLog;
                            } else {
                                const double stepBound = std::max(4.0 * std::abs(residualLog), 0.50);
                                stepDelta = std::clamp(andersonStep, -stepBound, stepBound);
                            }
                        }
                        const double nextLogViscosity =
                            std::clamp(currentLogViscosity + stepDelta, staticEdge.logFaultFloorViscosity,
                                       staticEdge.logDamagedViscosity);
                        edgeState.previousResidualLog = residualLog;
                        edgeState.previousStepLog = nextLogViscosity - currentLogViscosity;
                        const std::uint8_t flags = edgeFlagsBuffer[edgeIndex];
                        const bool allowDirectFastPath = !extrapolation.accepted && (edgeAitkenWeight == 1.0) &&
                                                         ((flags & edgeFlagHasDirectTargetViscosity) != 0U);
                        commitEdgeNextLogViscosity(
                            edgeIndex, currentLogViscosity, targetLogViscosity, nextLogViscosity,
                            directTargetBuffer[edgeIndex], allowDirectFastPath,
                            (flags & edgeFlagStabilizationWeightsAdjusted) != 0U, stabilizationDurationSeconds,
                            staticEdge, edgeState, effectiveYieldPointer, viscousStiffnessPointer,
                            exponentialInputs.data(), exponentialEdgeIndices.data(), exponentialBatchCount,
                            localShiftedEdgeCount, localTopologyShiftedEdgeCount, localTopologyRupturedEdgeCount);
                    }
                    flushExponentialViscosityTile(exponentialBatchCount, exponentialInputs.data(),
                                                  exponentialOutputs.data(), exponentialEdgeIndices.data(), staticEdges,
                                                  edgeStates, stabilizationDurationSeconds, effectiveYieldPointer,
                                                  viscousStiffnessPointer);
                }
                workspace.chunkShiftedEdgeCount[chunkIndex] = localShiftedEdgeCount;
                workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = localTopologyShiftedEdgeCount;
                workspace.chunkTopologyRupturedEdgeCount[chunkIndex] = localTopologyRupturedEdgeCount;
            });
    } else if (!isFinalPicardPass && enableAndersonAccelerationOnThisPass) {
        workspace.andersonPreviousResidualNormSquared = globalResidualNormSquared;
        workspace.andersonHistoryCount = 0U;
        workspace.andersonNextSlot = 0U;
        workspace.andersonHasPrevious = true;
    }

    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.shiftedEdgeCount += workspace.chunkShiftedEdgeCount[chunkIndex];
        summary.topologyShiftedEdgeCount += workspace.chunkTopologyShiftedEdgeCount[chunkIndex];
        summary.topologyRupturedEdgeCount += workspace.chunkTopologyRupturedEdgeCount[chunkIndex];
    }
    const std::size_t chatteringStabilizationEdgeAllowance = std::max<std::size_t>(2U, edgeCount / 4096U);
    summary.stabilizationWeightsChanged = (totalStabilizationShiftedEdgeCount > chatteringStabilizationEdgeAllowance);
    if (edgeCount > 0U) {
        summary.rootMeanSquareLogChange = std::sqrt(globalResidualNormSquared / static_cast<double>(edgeCount));
    }
    if (isFinalPicardPass) {
        for (const double value : workspace.chunkMaximumTensileStress) {
            summary.maximumTensileStressPascals = std::max(summary.maximumTensileStressPascals, value);
        }
    }
    return summary;
}

} // namespace derivean::simulation::columnTectonics::detail
