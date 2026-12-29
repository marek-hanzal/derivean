#include "stratified-daytime-coupling/fn/CoupleOverlappingStratifiedTilesWithSurfaceFlow.hpp"

#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalCoupledSurfaceFlowStep.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveDaytimeSessionHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"
#include "stratified-daytime-coupling/fn/InternalPartitionedFlowSlices.hpp"
#include "stratified-daytime-coupling/fn/InternalTileVisualDirtyBounds.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

LiveStratifiedDaytimeStepOutcome coupleOverlappingStratifiedTilesWithSurfaceFlow(
    StratifiedMatterVolumeTileCache& tileCache,
    std::span<const std::shared_ptr<const StratifiedMatterVolumeTile>> orderedTiles,
    std::span<const StratifiedDaytimeStepParameters> perTileParameters,
    surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch,
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>* surfaceFlowDissolvedSolutes,
    double stepDeltaSeconds, bool advanceSurfaceFlowHydrodynamics, std::uint32_t surfaceFlowSubstepCount,
    core::WorkQueue* workQueue, std::vector<std::uint8_t>* tileStepAcceptedFlagsOut,
    std::optional<std::uint64_t> committedQuantumIndex, std::optional<double> committedPhysicalSeconds,
    const detail::MultiTileSurfaceFlowPartition* prebuiltPartition) {
    LiveStratifiedDaytimeStepOutcome outcome{};
    const std::size_t tileCount = orderedTiles.size();
    outcome.activeTileCount = tileCount;
    if (tileStepAcceptedFlagsOut != nullptr) {
        tileStepAcceptedFlagsOut->assign(tileCount, 0U);
    }
    if (tileCount == 0U || perTileParameters.size() != tileCount || !std::isfinite(stepDeltaSeconds) ||
        !(stepDeltaSeconds > 0.0)) {
        return outcome;
    }

    detail::MultiTileSurfaceFlowPartition ownedPartition{};
    if (prebuiltPartition == nullptr) {
        ownedPartition = detail::buildMultiTileSurfaceFlowPartition(orderedTiles, activeSurfaceFlowPatch, workQueue);
    }
    const detail::MultiTileSurfaceFlowPartition& partition =
        prebuiltPartition != nullptr ? *prebuiltPartition : ownedPartition;
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> localFallbackSolutes{};
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>* effectiveSolutes = surfaceFlowDissolvedSolutes;
    if (partition.valid) {
        const std::size_t flowCellCount = activeSurfaceFlowPatch->state.cells.size();
        if (effectiveSolutes == nullptr) {
            localFallbackSolutes.assign(flowCellCount, std::array<double, maximumReactiveSoluteSpeciesCount>{});
            effectiveSolutes = &localFallbackSolutes;
        } else if (effectiveSolutes->size() != flowCellCount) {
            effectiveSolutes->assign(flowCellCount, std::array<double, maximumReactiveSoluteSpeciesCount>{});
        }
    }

    std::vector<simulation::surfaceFlow::SurfaceFlowState> sliceStates{};
    std::vector<std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>> sliceSolutes{};
    std::vector<std::uint8_t> acceptedFlags(tileCount, 0U);
    if (partition.valid) {
        sliceStates.resize(tileCount);
        sliceSolutes.resize(tileCount);
    }

    bool anyFluidExchangedWithSurfaceFlow = false;
    bool anyTileHadDirtyRegion = false;
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *orderedTiles[tileIndex];
        StratifiedMatterVolume workingVolume = tile.volume;
        StratifiedDaytimeStepParameters tileParameters = perTileParameters[tileIndex];
        tileParameters.stepDeltaSeconds = stepDeltaSeconds;
        tileParameters.advanceCoupledSurfaceFlow = false;
        tileParameters.workQueue = workQueue;

        CoupledSurfaceFlowTarget sliceTarget{};
        CoupledSurfaceFlowTarget* sliceTargetPointer = nullptr;
        std::vector<double> tileWithdrawnByCell{};
        std::vector<double> tileDepositedByCell{};
        if (partition.valid) {
            detail::preparePhysicalFlowSlice(*activeSurfaceFlowPatch, *effectiveSolutes, sliceStates[tileIndex],
                                             sliceSolutes[tileIndex]);
            tileWithdrawnByCell.assign(sliceStates[tileIndex].cells.size(), 0.0);
            tileDepositedByCell.assign(sliceStates[tileIndex].cells.size(), 0.0);
            sliceTarget = makeCoupledSurfaceFlowTargetFromPatch(
                *activeSurfaceFlowPatch, partition.carrierFluidPropertyRowIndex, &sliceSolutes[tileIndex]);
            sliceTarget.state = &sliceStates[tileIndex];
            sliceTarget.localPatch = nullptr;
            sliceTarget.explicitColumnToSurfaceFlowCellIndex = &partition.columnToFlowCellByTile[tileIndex];
            sliceTarget.perCellWithdrawnFluidMassKilograms = &tileWithdrawnByCell;
            sliceTarget.perCellDepositedFluidMassKilograms = &tileDepositedByCell;
            sliceTargetPointer = &sliceTarget;
        }

        const StratifiedDaytimeStepReport report =
            advanceStratifiedDaytimeCouplingStep(workingVolume, tile.catalog, sliceTargetPointer, tileParameters);
        outcome.steppedAnyTile = true;
        outcome.allTileStepsAccepted = outcome.allTileStepsAccepted && report.stepAccepted;
        outcome.maximumRelativeMassError = std::max(outcome.maximumRelativeMassError, report.maximumRelativeMassError);
        if (!report.stepAccepted) {
            continue;
        }

        StratifiedTileDirtyBounds dirtyBounds{};
        bool committed = false;
        if (report.dirtyRegionMask.hasAnyDirtyRegion) {
            dirtyBounds =
                detail::buildVisualAndCollisionDirtyBounds(tile.volume, workingVolume, report.dirtyRegionMask);
            committed = tileCache.tryCommitSteppedVolumeFromSnapshot(tile.key, orderedTiles[tileIndex].get(),
                                                                     std::move(workingVolume), dirtyBounds,
                                                                     committedQuantumIndex, committedPhysicalSeconds);
        } else if (committedQuantumIndex.has_value() && committedPhysicalSeconds.has_value()) {
            committed = tileCache.tryAdvanceCleanTileTimestampFromSnapshot(
                tile.key, orderedTiles[tileIndex].get(), *committedQuantumIndex, *committedPhysicalSeconds);
        } else {
            committed = tileCache.isResidentTileSnapshotCurrent(tile.key, orderedTiles[tileIndex].get());
        }
        if (!committed) {
            outcome.allTileStepsAccepted = false;
            continue;
        }
        if (report.dirtyRegionMask.hasAnyDirtyRegion) {
            anyTileHadDirtyRegion = true;
            if (dirtyBounds.hasVisualOrCollisionChange) {
                outcome.anyTileMutated = true;
                ++outcome.mutatedTileCount;
                outcome.dirtyVolumetricBrickCount += report.dirtyRegionMask.dirtyVolumetricBricks.size();
            }
        }

        acceptedFlags[tileIndex] = 1U;
        if (tileStepAcceptedFlagsOut != nullptr) {
            (*tileStepAcceptedFlagsOut)[tileIndex] = 1U;
        }

        const double generalWeight =
            partition.valid ? detail::computeTileGeneralPartitionWeight(tileWithdrawnByCell, tileDepositedByCell,
                                                                        partition.flowCellShareByTile[tileIndex])
                            : 1.0;
        const double weightedWithdrawnFlow =
            partition.valid
                ? detail::computeWeightedCellSum(tileWithdrawnByCell, partition.flowCellShareByTile[tileIndex])
                : (report.infiltratedSurfaceFlowFluidMassKilograms + report.lateralBankImbibedFluidMassKilograms);
        const double weightedSpringFlow =
            partition.valid
                ? detail::computeWeightedCellSum(tileDepositedByCell, partition.flowCellShareByTile[tileIndex])
                : report.springDischargedFluidMassKilograms;
        outcome.totalInfiltratedFluidMassKilograms +=
            generalWeight * report.infiltratedRainfallFluidMassKilograms + weightedWithdrawnFlow;
        outcome.totalSpringDischargedFluidMassKilograms += weightedSpringFlow;
        outcome.totalNetFluidBoundaryFluxKilograms +=
            generalWeight * detail::computeStepNetFluidBoundaryFluxKilograms(report.stepBoundaryFluxes);
        outcome.totalSolidifiedCarrierFluidMassKilograms +=
            generalWeight * report.stepInternalPhaseTransfers.baseTransfers.solidifiedCarrierFluidMassKilograms;
        outcome.totalLandslideMovedSolidMassKilograms += generalWeight * report.landslideMovedSolidMassKilograms;
        outcome.totalAerodynamicDeflatedSolidMassKilograms +=
            generalWeight * report.aerodynamicDeflatedSolidMassKilograms;
        outcome.totalImpactorExcavatedSolidMassKilograms += generalWeight * report.impactorExcavatedSolidMassKilograms;
        outcome.totalCoseismicCollapsedSpanCount += report.coseismicCollapsedSpanCount;
        for (const auto& debris : report.collapsedDebrisRecords) {
            outcome.collapsedDebrisRecords.push_back(debris);
        }
        if (report.infiltratedSurfaceFlowFluidMassKilograms > 0.0 ||
            report.lateralBankImbibedFluidMassKilograms > 0.0 || report.springDischargedFluidMassKilograms > 0.0) {
            anyFluidExchangedWithSurfaceFlow = true;
        }
    }

    if (partition.valid) {
        bool bedElevationModified = false;
        if (anyFluidExchangedWithSurfaceFlow || anyTileHadDirtyRegion || advanceSurfaceFlowHydrodynamics) {
            detail::recombinePartitionedSurfaceFlowSlices(*activeSurfaceFlowPatch, *effectiveSolutes, partition,
                                                          sliceStates, sliceSolutes, acceptedFlags,
                                                          bedElevationModified);
        }
        if (advanceSurfaceFlowHydrodynamics) {
            CoupledSurfaceFlowTarget fullTarget = makeCoupledSurfaceFlowTargetFromPatch(
                *activeSurfaceFlowPatch, partition.carrierFluidPropertyRowIndex, effectiveSolutes);
            CoupledDaytimeBoundaryFluxes hydrodynamicFluxes{};
            CoupledDaytimePhaseTransfers hydrodynamicTransfers{};
            simulation::surfaceFlow::SurfaceFlowLedger hydrodynamicLedger{};
            const bool flowStepped = detail::advanceCoupledSurfaceFlowHydrodynamics(
                fullTarget, stepDeltaSeconds, surfaceFlowSubstepCount, workQueue, hydrodynamicFluxes,
                hydrodynamicTransfers, hydrodynamicLedger);
            outcome.totalNetFluidBoundaryFluxKilograms += hydrodynamicFluxes.surfaceFlowOpenBoundaryFluidMassKilograms;
            outcome.totalSolidifiedCarrierFluidMassKilograms +=
                hydrodynamicTransfers.baseTransfers.solidifiedCarrierFluidMassKilograms;
            outcome.allTileStepsAccepted = outcome.allTileStepsAccepted && flowStepped;
            outcome.surfaceFlowModified = true;
        } else {
            outcome.surfaceFlowModified = anyFluidExchangedWithSurfaceFlow || bedElevationModified;
        }
    }

    return outcome;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
