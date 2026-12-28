#include "stratified-daytime-coupling/fn/CoupleOverlappingStratifiedTilesWithSurfaceFlow.hpp"

#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalCoupledSurfaceFlowStep.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"
#include "stratified-daytime-coupling/fn/InternalPartitionedFlowSlices.hpp"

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
    core::WorkQueue* workQueue, std::vector<std::uint8_t>* tileStepAcceptedFlagsOut) {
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

    const detail::MultiTileSurfaceFlowPartition partition =
        detail::buildMultiTileSurfaceFlowPartition(orderedTiles, activeSurfaceFlowPatch);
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
    std::vector<std::uint8_t> cellHadDirtySpan{};
    if (partition.valid) {
        sliceStates.resize(tileCount);
        sliceSolutes.resize(tileCount);
        cellHadDirtySpan.assign(activeSurfaceFlowPatch->state.cells.size(), 0U);
    }

    bool anyFluidExchangedWithSurfaceFlow = false;
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *orderedTiles[tileIndex];
        StratifiedMatterVolume workingVolume = tile.volume;
        StratifiedDaytimeStepParameters tileParameters = perTileParameters[tileIndex];
        tileParameters.stepDeltaSeconds = stepDeltaSeconds;
        tileParameters.advanceCoupledSurfaceFlow = false;
        tileParameters.workQueue = workQueue;

        CoupledSurfaceFlowTarget sliceTarget{};
        CoupledSurfaceFlowTarget* sliceTargetPointer = nullptr;
        if (partition.valid) {
            detail::preparePartitionedFlowSlice(*activeSurfaceFlowPatch, *effectiveSolutes,
                                                partition.flowCellShareByTile[tileIndex], sliceStates[tileIndex],
                                                sliceSolutes[tileIndex]);
            sliceTarget = makeCoupledSurfaceFlowTargetFromPatch(
                *activeSurfaceFlowPatch, partition.carrierFluidPropertyRowIndex, &sliceSolutes[tileIndex]);
            sliceTarget.state = &sliceStates[tileIndex];
            sliceTarget.localPatch = nullptr;
            sliceTarget.explicitColumnToSurfaceFlowCellIndex = &partition.columnToFlowCellByTile[tileIndex];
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
        if (tileStepAcceptedFlagsOut != nullptr) {
            (*tileStepAcceptedFlagsOut)[tileIndex] = 1U;
        }

        outcome.totalInfiltratedFluidMassKilograms += report.infiltratedRainfallFluidMassKilograms +
                                                      report.infiltratedSurfaceFlowFluidMassKilograms +
                                                      report.lateralBankImbibedFluidMassKilograms;
        outcome.totalSpringDischargedFluidMassKilograms += report.springDischargedFluidMassKilograms;
        const auto& fluxes = report.stepBoundaryFluxes;
        outcome.totalNetFluidBoundaryFluxKilograms +=
            fluxes.rainfallInflowCarrierFluidMassKilograms + fluxes.continuumRechargeInflowCarrierFluidMassKilograms +
            fluxes.surfaceFlowOpenBoundaryFluidMassKilograms - fluxes.uncoupledSurfaceRunoffFluidMassKilograms -
            fluxes.externalSeepageOutflowFluidMassKilograms - fluxes.evaporatedCarrierFluidMassKilograms -
            fluxes.weatheredExportCarrierFluidMassKilograms - fluxes.landslideExportCarrierFluidMassKilograms -
            fluxes.aeolianExportCarrierFluidMassKilograms - fluxes.impactorEscapeCarrierFluidMassKilograms -
            fluxes.ballisticExportCarrierFluidMassKilograms;
        outcome.totalSolidifiedCarrierFluidMassKilograms +=
            report.stepInternalPhaseTransfers.baseTransfers.solidifiedCarrierFluidMassKilograms;
        outcome.totalLandslideMovedSolidMassKilograms += report.landslideMovedSolidMassKilograms;
        outcome.totalAerodynamicDeflatedSolidMassKilograms += report.aerodynamicDeflatedSolidMassKilograms;
        outcome.totalImpactorExcavatedSolidMassKilograms += report.impactorExcavatedSolidMassKilograms;
        outcome.totalCoseismicCollapsedSpanCount += report.coseismicCollapsedSpanCount;
        for (const auto& debris : report.collapsedDebrisRecords) {
            outcome.collapsedDebrisRecords.push_back(debris);
        }
        if (report.infiltratedSurfaceFlowFluidMassKilograms > 0.0 ||
            report.lateralBankImbibedFluidMassKilograms > 0.0 || report.springDischargedFluidMassKilograms > 0.0) {
            anyFluidExchangedWithSurfaceFlow = true;
        }

        if (report.dirtyRegionMask.hasAnyDirtyRegion) {
            if (partition.valid) {
                const auto& columnMap = partition.columnToFlowCellByTile[tileIndex];
                const std::size_t columnCount =
                    std::min(columnMap.size(), report.dirtyRegionMask.dirtyColumnFlags.size());
                for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    if (report.dirtyRegionMask.dirtyColumnFlags[columnIndex] != 0U &&
                        columnMap[columnIndex] != invalidCoupledSurfaceFlowCellIndex &&
                        columnMap[columnIndex] < cellHadDirtySpan.size()) {
                        cellHadDirtySpan[columnMap[columnIndex]] = 1U;
                    }
                }
            }
            const StratifiedTileDirtyBounds dirtyBounds =
                detail::buildVisualAndCollisionDirtyBounds(tile.volume, workingVolume, report.dirtyRegionMask);
            const bool committed = tileCache.mutateResidentTileWithDirtyBounds(
                tile.key, [&](StratifiedMatterVolumeTile& mutableTile, StratifiedTileDirtyBounds& boundsOut) {
                    mutableTile.volume = std::move(workingVolume);
                    boundsOut = dirtyBounds;
                    return true;
                });
            if (committed && dirtyBounds.hasVisualOrCollisionChange) {
                outcome.anyTileMutated = true;
                ++outcome.mutatedTileCount;
                outcome.dirtyVolumetricBrickCount += report.dirtyRegionMask.dirtyVolumetricBricks.size();
            }
        }
    }

    if (partition.valid) {
        bool bedElevationModified = false;
        const bool anyCellDirty =
            std::any_of(cellHadDirtySpan.begin(), cellHadDirtySpan.end(), [](std::uint8_t flag) noexcept {
                return flag != 0U;
            });
        if (anyFluidExchangedWithSurfaceFlow || anyCellDirty || advanceSurfaceFlowHydrodynamics) {
            detail::recombinePartitionedSurfaceFlowSlices(*activeSurfaceFlowPatch, *effectiveSolutes, partition,
                                                          sliceStates, sliceSolutes, cellHadDirtySpan,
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
