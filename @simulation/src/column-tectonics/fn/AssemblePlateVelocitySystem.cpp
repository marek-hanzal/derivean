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

void initializePlateVelocitySystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   const StaticStrainRateGeometry& strainRateGeometry, bool hasCommittedPlateVelocity,
                                   double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize,
                                   std::size_t cellChunkCount, std::size_t edgeChunkCount,
                                   PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    workspace.edgeEffectiveViscosity.resize(edgeCount);
    workspace.edgeLogEffectiveViscosity.resize(edgeCount);
    workspace.edgeEffectiveYieldFraction.resize(edgeCount);
    workspace.edgeNormalStrainWeight.resize(edgeCount);
    workspace.edgeConvergentTrenchFactor.resize(edgeCount);
    workspace.edgeViscousStiffness.resize(edgeCount);
    workspace.edgeStrainRatePerSecond.resize(edgeCount);
    workspace.edgePlasticStrainRatePerSecond.resize(edgeCount);
    workspace.edgeNormalVelocityMetersPerSecond.resize(edgeCount);
    workspace.edgeRiftOpeningFactor.resize(edgeCount);
    workspace.edgeEffectiveStressPascals.resize(edgeCount);
    workspace.chunkMaximumLogViscosityChange.resize(edgeChunkCount);
    workspace.chunkShiftedEdgeCount.resize(edgeChunkCount);
    workspace.chunkTopologyShiftedEdgeCount.resize(edgeChunkCount);
    workspace.edgeLogViscosityAtLastPreconditionerBuild.resize(edgeCount);
    workspace.edgeLogViscosityAtLastTopologyBuild.resize(edgeCount);
    workspace.chunkVelocityDifferenceSquared.resize(cellChunkCount);
    workspace.chunkVelocityNormSquared.resize(cellChunkCount);
    workspace.chunkMaximumTensileStress.resize(edgeChunkCount);
    workspace.edgePreviousResidualLog.assign(edgeCount, 0.0);
    workspace.edgePreviousStepLog.assign(edgeCount, 0.0);
    workspace.previousPicardVelocity.assign(cellCount, core::Vector3Double{});
    workspace.membraneWorkspace.hasValidMultigridHierarchy = false;
    workspace.membraneWorkspace.coarseSpace.reset();
    workspace.membraneWorkspace.rigidPlateMultigridHierarchy.reset();
    workspace.membraneWorkspace.useRigidPlateMultigrid = false;

    if (hasCommittedPlateVelocity) {
        // Seed pass-0 effective viscosity directly on the committed step's yield surface so the warm-started
        // displacementMeters initial guess stays consistent with active yielded plate boundaries instead of spiking
        // residuals 100x on pass 0.
        computeIntactWeightedCellVorticityPerSecond(grid, workspace.membraneWorkspace.displacementMeters,
                                                    workspace.edgeSeedDamage, workspace.intactCellVorticityPerSecond,
                                                    workQueue, &strainRateGeometry);
        const auto* edgeShearEntries = strainRateGeometry.edgeShearEntries.data();
        const auto* velocityData = workspace.membraneWorkspace.displacementMeters.data();
        const double* vorticityData = workspace.intactCellVorticityPerSecond.data();
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t firstCell = edge.firstCellIndex;
                    const std::uint32_t secondCell = edge.secondCellIndex;
                    const double velocityFromFirst =
                        core::computeDotProduct(velocityData[firstCell], edge.outwardTangentFromFirst);
                    const double velocityFromSecond =
                        core::computeDotProduct(velocityData[secondCell], edge.outwardTangentFromSecond);
                    const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                    const double normalStrainRate =
                        std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                    const double strainRate =
                        computeKillingInvariantEdgeStrainRateFast(edgeShearEntries[edgeIndex], firstCell, secondCell,
                                                                  velocityData, vorticityData, normalStrainRate);
                    const double normalStrainFraction =
                        (strainRate > 1.0e-30) ? std::clamp(normalStrainRate / strainRate, 0.0, 1.0) : 1.0;
                    workspace.edgeNormalStrainWeight[edgeIndex] = normalStrainFraction * normalStrainFraction;
                    const double positiveConvergence = std::max(0.0, edgeConvergence);
                    workspace.edgeConvergentTrenchFactor[edgeIndex] =
                        workspace.edgeSubductionTrenchContrast[edgeIndex] *
                        (positiveConvergence / (positiveConvergence + activeCollisionVelocityScaleMetersPerSecond));

                    const double intactViscosity = workspace.edgeIntactViscosity[edgeIndex];
                    const double damagedViscosity = workspace.edgeDamagedViscosity[edgeIndex];
                    const double faultFloorViscosity = workspace.edgeFaultFloorViscosity[edgeIndex];
                    const double meanSolid = workspace.edgeMeanSolid[edgeIndex];
                    const double solidYieldGate = computeSolidYieldGate(meanSolid);
                    double seededViscosity = damagedViscosity;
                    double seededLogViscosity = workspace.edgeLogDamagedViscosity[edgeIndex];
                    if (solidYieldGate > 0.0 && workspace.edgeMeanBrittle[edgeIndex] > 1.0 && strainRate > 1.0e-22) {
                        const double yieldStressPascals = workspace.edgeYieldStressPascals[edgeIndex];
                        const double trialStressPascals = 2.0 * damagedViscosity * meanSolid * strainRate;
                        if (trialStressPascals > yieldStressPascals) {
                            const double yieldedViscosity =
                                std::clamp(yieldStressPascals / (2.0 * meanSolid * strainRate), faultFloorViscosity,
                                           damagedViscosity);
                            const double yieldedLogViscosity = (yieldedViscosity == faultFloorViscosity)
                                                                   ? workspace.edgeLogFaultFloorViscosity[edgeIndex]
                                                                   : std::log(std::max(yieldedViscosity, 1.0));
                            seededLogViscosity =
                                workspace.edgeLogDamagedViscosity[edgeIndex] +
                                solidYieldGate * (yieldedLogViscosity - workspace.edgeLogDamagedViscosity[edgeIndex]);
                            seededViscosity =
                                (solidYieldGate >= 1.0)
                                    ? yieldedViscosity
                                    : std::clamp(std::exp(seededLogViscosity), faultFloorViscosity, damagedViscosity);
                        }
                    }
                    workspace.edgeEffectiveViscosity[edgeIndex] = seededViscosity;
                    workspace.edgeLogEffectiveViscosity[edgeIndex] = seededLogViscosity;
                    const double yieldedRatio = 1.0 - seededViscosity / std::max(intactViscosity, 1.0);
                    workspace.edgeEffectiveYieldFraction[edgeIndex] =
                        std::clamp(std::max(workspace.edgeSeedDamage[edgeIndex], yieldedRatio), 0.0,
                                   columnFracture::maximumDamageValue);
                    workspace.edgeViscousStiffness[edgeIndex] =
                        computeEdgeViscousStiffness(workspace, edgeIndex, stabilizationDurationSeconds);
                }
            });
    } else {
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    workspace.edgeEffectiveViscosity[edgeIndex] = workspace.edgeDamagedViscosity[edgeIndex];
                    workspace.edgeLogEffectiveViscosity[edgeIndex] = workspace.edgeLogDamagedViscosity[edgeIndex];
                    workspace.edgeEffectiveYieldFraction[edgeIndex] = workspace.edgeSeedDamage[edgeIndex];
                    workspace.edgeNormalStrainWeight[edgeIndex] = 1.0;
                    workspace.edgeConvergentTrenchFactor[edgeIndex] = 0.0;
                    workspace.edgeViscousStiffness[edgeIndex] =
                        computeEdgeViscousStiffness(workspace, edgeIndex, stabilizationDurationSeconds);
                }
            });
    }
}

} // namespace derivean::simulation::columnTectonics::detail
