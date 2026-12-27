#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

bool assembleRightHandSideWithSlabPull(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       std::span<const core::Vector3Double> activeSlabPullForces,
                                       std::span<const double> activeSlabDragStiffness,
                                       bool detectSignificantDragChange, std::size_t adaptiveCellChunkSize,
                                       std::size_t cellChunkCount, PlateVelocityWorkspace& workspace,
                                       core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint32_t localDragChangedCount = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                core::Vector3Double force = workspace.baseRightHandSideNoSlab[cellIndex];
                const double solidWeight = workspace.cellSolidFraction[cellIndex];
                double slabDrag = 0.0;
                if (solidWeight > 1.0e-4) {
                    if (cellIndex < activeSlabPullForces.size()) {
                        force =
                            core::addVectors(force, core::scaleVector(activeSlabPullForces[cellIndex], solidWeight));
                    }
                    if (cellIndex < activeSlabDragStiffness.size()) {
                        slabDrag = solidWeight * activeSlabDragStiffness[cellIndex];
                    }
                }
                const double nextTotalDrag = workspace.cellDragStiffness[cellIndex] + slabDrag;
                if (detectSignificantDragChange) {
                    const double previousTotalDrag = workspace.cellTotalDragStiffness[cellIndex];
                    if (nextTotalDrag > 2.0 * previousTotalDrag || previousTotalDrag > 2.0 * nextTotalDrag) {
                        ++localDragChangedCount;
                    }
                }
                workspace.cellTotalDragStiffness[cellIndex] = nextTotalDrag;
                const auto& normal = grid.cellDirections[cellIndex];
                workspace.membraneWorkspace.rightHandSideNewtons[cellIndex] =
                    core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
            }
            if (detectSignificantDragChange) {
                workspace.chunkDragChangedCellCount[chunkIndex] = localDragChangedCount;
            }
        });
    // Balance net global driving torque before PCG so asymmetric one-sided slab pull cannot spin S^2.
    removeNetRigidRotationOnSphere(grid, workspace.cellTotalDragStiffness,
                                   workspace.membraneWorkspace.rightHandSideNewtons, true, workQueue);
    if (!detectSignificantDragChange) {
        return false;
    }
    std::size_t totalDragChangedCells = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalDragChangedCells += workspace.chunkDragChangedCellCount[chunkIndex];
    }
    return totalDragChangedCells * 400U > static_cast<std::size_t>(cellCount);
}

InitializedPlateVelocitySystem initializePlateVelocitySystem(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    bool hasCommittedPlateVelocity, bool reusePreviousHierarchyTopology, double stabilizationDurationSeconds,
    std::size_t adaptiveEdgeChunkSize, std::size_t cellChunkCount, std::size_t edgeChunkCount,
    PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    const bool hasReusableHierarchy =
        reusePreviousHierarchyTopology && hasCommittedPlateVelocity && workspace.picardEdgeState.size() == edgeCount &&
        workspace.membraneWorkspace.rigidPlateMultigridHierarchy.isValid &&
        workspace.membraneWorkspace.rigidPlateMultigridHierarchy.fineCellCount == cellCount;

    workspace.picardEdgeState.resize(edgeCount);
    workspace.edgeEffectiveYieldFraction.resize(edgeCount);
    workspace.edgeViscousStiffness.resize(edgeCount);
    workspace.edgeStrainRatePerSecond.resize(edgeCount);
    workspace.edgePlasticStrainRatePerSecond.resize(edgeCount);
    workspace.edgeNormalVelocityMetersPerSecond.resize(edgeCount);
    workspace.edgeRiftOpeningFactor.resize(edgeCount);
    workspace.edgeEffectiveStressPascals.resize(edgeCount);
    workspace.chunkMaximumLogViscosityChange.resize(edgeChunkCount);
    workspace.chunkShiftedEdgeCount.resize(edgeChunkCount);
    workspace.chunkTopologyShiftedEdgeCount.resize(edgeChunkCount);
    workspace.chunkStabilizationWeightsChanged.resize(edgeChunkCount);
    workspace.chunkVelocityDifferenceSquared.resize(cellChunkCount);
    workspace.chunkVelocityNormSquared.resize(cellChunkCount);
    workspace.chunkMaximumTensileStress.resize(edgeChunkCount);
    workspace.previousPicardVelocity.resize(cellCount);
    if (hasCommittedPlateVelocity) {
        std::copy(workspace.membraneWorkspace.displacementMeters.begin(),
                  workspace.membraneWorkspace.displacementMeters.end(), workspace.previousPicardVelocity.begin());
    } else {
        std::fill(workspace.previousPicardVelocity.begin(), workspace.previousPicardVelocity.end(),
                  core::Vector3Double{});
    }
    workspace.membraneWorkspace.hasValidMultigridHierarchy = false;
    workspace.membraneWorkspace.coarseSpace.reset();
    if (!hasReusableHierarchy) {
        workspace.membraneWorkspace.rigidPlateMultigridHierarchy.reset();
        workspace.membraneWorkspace.useRigidPlateMultigrid = false;
    }

    const auto* staticEdges = workspace.staticEdgeRheology.data();
    auto* edgeStates = workspace.picardEdgeState.data();
    double* effectiveYieldPointer = workspace.edgeEffectiveYieldFraction.data();
    double* viscousStiffnessPointer = workspace.edgeViscousStiffness.data();

    if (hasCommittedPlateVelocity) {
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    effectiveYieldPointer[edgeIndex] = staticEdges[edgeIndex].seedDamage;
                }
            });
        computeIntactWeightedCellVorticityPerSecond(
            grid, workspace.membraneWorkspace.displacementMeters, workspace.edgeEffectiveYieldFraction,
            workspace.intactCellVorticityPerSecond, workQueue, &strainRateGeometry);
        const auto* edgeShearEntries = strainRateGeometry.edgeShearEntries.data();
        const auto* velocityData = workspace.membraneWorkspace.displacementMeters.data();
        const double* vorticityData = workspace.intactCellVorticityPerSecond.data();
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                std::uint32_t localTopologyShifted = 0U;
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const PlateEdgeKinematics kinematics =
                        evaluatePlateEdgeKinematics(edgeShearEntries[edgeIndex], velocityData, vorticityData);
                    const double strainRate = kinematics.strainRatePerSecond;
                    const double normalStrainFraction =
                        (strainRate > 1.0e-30) ? std::clamp(kinematics.normalStrainRatePerSecond / strainRate, 0.0, 1.0)
                                               : 1.0;
                    const double positiveConvergence = std::max(0.0, kinematics.edgeConvergenceMetersPerSecond);

                    const auto& staticEdge = staticEdges[edgeIndex];
                    double seededViscosity = staticEdge.damagedViscosityPascalSeconds;
                    double seededLogViscosity = staticEdge.logDamagedViscosity;
                    if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
                        strainRate > 1.0e-22) {
                        const double trialStressPascals =
                            staticEdge.damagedViscosityPascalSeconds * staticEdge.twoMeanSolid * strainRate;
                        if (trialStressPascals > staticEdge.yieldStressPascals) {
                            const double yieldedViscosity = std::clamp(
                                staticEdge.yieldStressPascals / (staticEdge.twoMeanSolid * strainRate),
                                staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
                            const double yieldedLogViscosity =
                                (yieldedViscosity == staticEdge.faultFloorViscosityPascalSeconds)
                                    ? staticEdge.logFaultFloorViscosity
                                    : std::log(std::max(yieldedViscosity, 1.0));
                            seededLogViscosity =
                                staticEdge.logDamagedViscosity +
                                staticEdge.solidYieldGate * (yieldedLogViscosity - staticEdge.logDamagedViscosity);
                            seededViscosity = (staticEdge.solidYieldGate >= 1.0)
                                                  ? yieldedViscosity
                                                  : std::clamp(std::exp(seededLogViscosity),
                                                               staticEdge.faultFloorViscosityPascalSeconds,
                                                               staticEdge.damagedViscosityPascalSeconds);
                        }
                    }

                    const double previousTopologyLog = hasReusableHierarchy
                                                           ? edgeStates[edgeIndex].logViscosityAtLastTopologyBuild
                                                           : seededLogViscosity;
                    if (hasReusableHierarchy && std::abs(seededLogViscosity - previousTopologyLog) > 0.75) {
                        ++localTopologyShifted;
                    }
                    const PicardPlateEdgeState initialState{
                        .effectiveViscosityPascalSeconds = seededViscosity,
                        .logEffectiveViscosity = seededLogViscosity,
                        .normalStrainWeight = normalStrainFraction * normalStrainFraction,
                        .convergentTrenchFactor =
                            staticEdge.subductionTrenchContrast *
                            (positiveConvergence / (positiveConvergence + activeCollisionVelocityScaleMetersPerSecond)),
                        .convergentThickeningWeight =
                            computeTargetConvergentThickeningWeight(kinematics.edgeConvergenceMetersPerSecond),
                        .previousResidualLog = 0.0,
                        .previousStepLog = 0.0,
                        .logViscosityAtLastPreconditionerBuild = seededLogViscosity,
                        .logViscosityAtLastTopologyBuild = previousTopologyLog,
                    };
                    edgeStates[edgeIndex] = initialState;
                    const double yieldedRatio = 1.0 - seededViscosity * staticEdge.inverseIntactViscosity;
                    const double effectiveYield = std::clamp(std::max(staticEdge.seedDamage, yieldedRatio), 0.0,
                                                             columnFracture::maximumDamageValue);
                    effectiveYieldPointer[edgeIndex] = effectiveYield;
                    viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
                        staticEdge, initialState, effectiveYield, stabilizationDurationSeconds);
                }
                workspace.chunkTopologyShiftedEdgeCount[chunkIndex] = localTopologyShifted;
            });
        if (hasReusableHierarchy) {
            std::size_t totalTopologyShifted = 0U;
            for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
                totalTopologyShifted += workspace.chunkTopologyShiftedEdgeCount[chunkIndex];
            }
            if (totalTopologyShifted * 6U <= edgeCount) {
                return InitializedPlateVelocitySystem{
                    .canReuseTopology = true,
                    .initialTopologyShiftedEdgeCount = totalTopologyShifted,
                };
            }
            workspace.membraneWorkspace.rigidPlateMultigridHierarchy.reset();
            workspace.membraneWorkspace.useRigidPlateMultigrid = false;
        }
        return {};
    }

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& staticEdge = staticEdges[edgeIndex];
                const PicardPlateEdgeState initialState{
                    .effectiveViscosityPascalSeconds = staticEdge.damagedViscosityPascalSeconds,
                    .logEffectiveViscosity = staticEdge.logDamagedViscosity,
                    .normalStrainWeight = 1.0,
                    .convergentTrenchFactor = 0.0,
                    .convergentThickeningWeight = 1.0,
                    .previousResidualLog = 0.0,
                    .previousStepLog = 0.0,
                    .logViscosityAtLastPreconditionerBuild = staticEdge.logDamagedViscosity,
                    .logViscosityAtLastTopologyBuild = staticEdge.logDamagedViscosity,
                };
                edgeStates[edgeIndex] = initialState;
                effectiveYieldPointer[edgeIndex] = staticEdge.seedDamage;
                viscousStiffnessPointer[edgeIndex] = computeEdgeViscousStiffness(
                    staticEdge, initialState, staticEdge.seedDamage, stabilizationDurationSeconds);
            }
        });
    return {};
}

} // namespace derivean::simulation::columnTectonics::detail
