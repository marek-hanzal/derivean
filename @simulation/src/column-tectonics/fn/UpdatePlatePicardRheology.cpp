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
    std::uint32_t picardIteration, bool isFinalPicardPass, bool useAitkenSecantOnThisPass,
    bool usePreSlabRefreshUnderRelaxation, double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize,
    std::size_t edgeChunkCount, PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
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
            double localMaximumLogChange = 0.0;
            double localMaximumTensileStress = 0.0;
            std::uint32_t localShiftedEdgeCount = 0U;
            std::uint32_t localTopologyShiftedEdgeCount = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const PlateEdgeKinematics kinematics =
                    evaluatePlateEdgeKinematics(edgeShearEntries[edgeIndex], velocityData, vorticityData);
                const double velocityFromFirst = kinematics.velocityFromFirstMetersPerSecond;
                const double velocityFromSecond = kinematics.velocityFromSecondMetersPerSecond;
                const double edgeConvergence = kinematics.edgeConvergenceMetersPerSecond;
                const double normalStrainRate = kinematics.normalStrainRatePerSecond;
                const double strainRate = kinematics.strainRatePerSecond;

                const auto& staticEdge = staticEdges[edgeIndex];
                auto& edgeState = edgeStates[edgeIndex];
                double targetLogViscosity = staticEdge.logDamagedViscosity;
                double directTargetViscosity = staticEdge.damagedViscosityPascalSeconds;
                bool hasDirectTargetViscosity = true;
                bool isActivelyYielding = false;

                if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
                    strainRate > 1.0e-22) {
                    const double damagedTrialStressPascals =
                        staticEdge.damagedViscosityPascalSeconds * staticEdge.twoMeanSolid * strainRate;
                    if (damagedTrialStressPascals > staticEdge.yieldStressPascals) {
                        isActivelyYielding = true;
                        const double yieldedViscosity = std::clamp(
                            staticEdge.yieldStressPascals / (staticEdge.twoMeanSolid * strainRate),
                            staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
                        const double yieldedLogViscosity =
                            (yieldedViscosity == staticEdge.faultFloorViscosityPascalSeconds)
                                ? staticEdge.logFaultFloorViscosity
                                : std::log(std::max(yieldedViscosity, 1.0));
                        if (staticEdge.solidYieldGate >= 1.0) {
                            targetLogViscosity = yieldedLogViscosity;
                            directTargetViscosity = yieldedViscosity;
                        } else {
                            targetLogViscosity =
                                staticEdge.logDamagedViscosity +
                                staticEdge.solidYieldGate * (yieldedLogViscosity - staticEdge.logDamagedViscosity);
                            hasDirectTargetViscosity = false;
                        }
                    }
                }

                const double currentLogViscosity = edgeState.logEffectiveViscosity;
                const double residualLog = targetLogViscosity - currentLogViscosity;
                if (residualLog != 0.0) {
                    localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                }

                if (!isFinalPicardPass) {
                    double relaxationWeight = baseRelaxationWeight;
                    if (useAitkenSecantOnThisPass) {
                        const double previousStep = edgeState.previousStepLog;
                        if (std::abs(previousStep) > 1.0e-9) {
                            const double previousResidual = edgeState.previousResidualLog;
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
                    const double nextLogViscosity =
                        std::clamp(currentLogViscosity + relaxationWeight * residualLog,
                                   staticEdge.logFaultFloorViscosity, staticEdge.logDamagedViscosity);
                    edgeState.previousResidualLog = residualLog;
                    edgeState.previousStepLog = nextLogViscosity - currentLogViscosity;

                    const double normalStrainFraction =
                        (strainRate > 1.0e-30) ? std::clamp(normalStrainRate / strainRate, 0.0, 1.0) : 1.0;
                    const double targetNormalStrainWeight = normalStrainFraction * normalStrainFraction;
                    const double positiveConvergence = std::max(0.0, edgeConvergence);
                    const double targetTrenchFactor =
                        staticEdge.subductionTrenchContrast *
                        (positiveConvergence / (positiveConvergence + activeCollisionVelocityScaleMetersPerSecond));
                    const double previousNormalStrainWeight = edgeState.normalStrainWeight;
                    const double previousTrenchFactor = edgeState.convergentTrenchFactor;
                    const double nextNormalStrainWeight =
                        previousNormalStrainWeight +
                        stabilizationRelaxation * (targetNormalStrainWeight - previousNormalStrainWeight);
                    const double nextTrenchFactor =
                        previousTrenchFactor + stabilizationRelaxation * (targetTrenchFactor - previousTrenchFactor);
                    edgeState.normalStrainWeight = nextNormalStrainWeight;
                    edgeState.convergentTrenchFactor = nextTrenchFactor;

                    const bool stabilizationWeightChanged =
                        (std::abs(nextNormalStrainWeight - previousNormalStrainWeight) > 1.0e-3) ||
                        (std::abs(nextTrenchFactor - previousTrenchFactor) > 1.0e-3);
                    if (nextLogViscosity != currentLogViscosity) {
                        edgeState.logEffectiveViscosity = nextLogViscosity;
                        double updatedViscosity = 0.0;
                        if (nextLogViscosity == staticEdge.logDamagedViscosity) {
                            updatedViscosity = staticEdge.damagedViscosityPascalSeconds;
                        } else if (nextLogViscosity == staticEdge.logFaultFloorViscosity) {
                            updatedViscosity = staticEdge.faultFloorViscosityPascalSeconds;
                        } else if (hasDirectTargetViscosity && relaxationWeight == 1.0 &&
                                   nextLogViscosity == targetLogViscosity) {
                            updatedViscosity = directTargetViscosity;
                        } else {
                            updatedViscosity =
                                std::clamp(std::exp(nextLogViscosity), staticEdge.faultFloorViscosityPascalSeconds,
                                           staticEdge.damagedViscosityPascalSeconds);
                        }
                        edgeState.effectiveViscosityPascalSeconds = updatedViscosity;
                        const double yieldedRatio = 1.0 - updatedViscosity * staticEdge.inverseIntactViscosity;
                        const double effectiveYield = std::clamp(std::max(staticEdge.seedDamage, yieldedRatio), 0.0,
                                                                 columnFracture::maximumDamageValue);
                        effectiveYieldPointer[edgeIndex] = effectiveYield;
                        viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
                            staticEdge, edgeState, effectiveYield, stabilizationDurationSeconds);
                    } else if (stabilizationWeightChanged) {
                        viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
                            staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds);
                    }
                    if (std::abs(nextLogViscosity - edgeState.logViscosityAtLastPreconditionerBuild) > 0.75) {
                        ++localShiftedEdgeCount;
                    }
                    if (std::abs(nextLogViscosity - edgeState.logViscosityAtLastTopologyBuild) > 0.75) {
                        ++localTopologyShiftedEdgeCount;
                    }
                } else {
                    workspace.edgeNormalVelocityMetersPerSecond[edgeIndex] =
                        0.5 * (velocityFromFirst - velocityFromSecond);
                    workspace.edgeStrainRatePerSecond[edgeIndex] = strainRate;

                    const double currentViscosity = edgeState.effectiveViscosityPascalSeconds;
                    const double actualStressPascals = currentViscosity * staticEdge.twoMeanSolid * strainRate;
                    double plasticStrainRate = 0.0;
                    if (isActivelyYielding) {
                        const double currentStabilizationViscosityMeters =
                            computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
                                staticEdge, edgeState, effectiveYieldPointer[edgeIndex], stabilizationDurationSeconds);
                        const double stabilizedSheetViscosity =
                            currentViscosity +
                            (staticEdge.fourMeanSolidLithosphere > 4.0e-4
                                 ? (currentStabilizationViscosityMeters / staticEdge.fourMeanSolidLithosphere)
                                 : 0.0);
                        const double stabilizedStressPascals =
                            stabilizedSheetViscosity * staticEdge.twoMeanSolid * strainRate;
                        const double onsetRamp =
                            std::clamp((stabilizedStressPascals - 0.85 * staticEdge.yieldStressPascals) /
                                           std::max(0.15 * staticEdge.yieldStressPascals, 1.0),
                                       0.0, 1.0);
                        const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
                        if (plasticOnsetWeight > 0.0) {
                            plasticStrainRate =
                                staticEdge.solidYieldGate * plasticOnsetWeight * strainRate *
                                std::max(0.0, 1.0 - currentViscosity * staticEdge.inverseIntactViscosity);
                        }
                    }
                    workspace.edgePlasticStrainRatePerSecond[edgeIndex] = plasticStrainRate;
                    workspace.edgeEffectiveStressPascals[edgeIndex] = actualStressPascals;

                    const double edgeDivergence = std::max(0.0, -edgeConvergence);
                    if (edgeDivergence > 0.0) {
                        localMaximumTensileStress = std::max(localMaximumTensileStress, actualStressPascals);
                    }
                    const double boundaryWeakness = effectiveYieldPointer[edgeIndex];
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
