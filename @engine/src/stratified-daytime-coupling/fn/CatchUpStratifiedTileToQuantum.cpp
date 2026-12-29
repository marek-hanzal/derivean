#include "stratified-daytime-coupling/fn/CatchUpStratifiedTileToQuantum.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveDaytimeSessionHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"
#include "stratified-daytime-coupling/fn/InternalTileVisualDirtyBounds.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedDaytimeCoupling {
namespace {

using namespace derivean::engine::stratifiedContinuum;

void mergeDirtyRegionMask(StratifiedDirtyRegionMask& target, const StratifiedDirtyRegionMask& source) {
    if (!source.hasAnyDirtyRegion) {
        return;
    }
    const std::size_t columnCount = source.dirtyColumnFlags.size();
    if (target.dirtyColumnFlags.size() != columnCount) {
        target.dirtyColumnFlags.assign(columnCount, 0U);
        target.dirtyColumnMinimumElevationMeters.assign(columnCount, std::numeric_limits<double>::infinity());
        target.dirtyColumnMaximumElevationMeters.assign(columnCount, -std::numeric_limits<double>::infinity());
    }
    target.hasAnyDirtyRegion = true;
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (source.dirtyColumnFlags[columnIndex] == 0U) {
            continue;
        }
        target.dirtyColumnFlags[columnIndex] = 1U;
        target.dirtyColumnMinimumElevationMeters[columnIndex] =
            std::min(target.dirtyColumnMinimumElevationMeters[columnIndex],
                     source.dirtyColumnMinimumElevationMeters[columnIndex]);
        target.dirtyColumnMaximumElevationMeters[columnIndex] =
            std::max(target.dirtyColumnMaximumElevationMeters[columnIndex],
                     source.dirtyColumnMaximumElevationMeters[columnIndex]);
    }
}

void commitLocalEventOverlay(StratifiedDaytimeSessionState& sessionState,
                             const detail::TileEventApplicationOverlay& localOverlay,
                             LiveStratifiedDaytimeStepOutcome& aggregateOutcome) {
    for (const auto& bolideKey : localOverlay.appliedBolideCraterEvents) {
        if (sessionState.appliedBolideCraterEvents.insert(bolideKey).second) {
            ++aggregateOutcome.newlyAppliedBolideCraterCount;
        }
    }
    for (const auto& [seismicKey, peakAcceleration] : localOverlay.appliedSeismicWavePeakAccelerations) {
        auto& recordedPeak = sessionState.appliedSeismicWavePeakAccelerations[seismicKey];
        if (peakAcceleration > recordedPeak) {
            recordedPeak = peakAcceleration;
            ++aggregateOutcome.newlyAppliedSeismicWaveCount;
        }
    }
}

} // namespace

bool catchUpStratifiedTileToQuantum(StratifiedMatterVolumeTileCache& tileCache,
                                    const std::shared_ptr<const StratifiedMatterVolumeTile>& tileSnapshot,
                                    const surfaceExplorer::SurfaceRelief* relief,
                                    StratifiedDaytimeSessionState& sessionState, std::uint64_t targetQuantumIndex,
                                    core::WorkQueue* workQueue, LiveStratifiedDaytimeStepOutcome& aggregateOutcome) {
    if (!tileSnapshot || targetQuantumIndex == 0U) {
        return true;
    }
    const std::uint64_t tileQuantum = tileCache.queryTileLastAdvancedQuantum(tileSnapshot->key);
    if (tileQuantum >= targetQuantumIndex) {
        return true;
    }
    const double targetPhysicalSeconds = static_cast<double>(targetQuantumIndex) * canonicalDaytimeQuantumSeconds;
    if (sessionState.recordedQuanta.empty()) {
        return tileCache.tryAdvanceCleanTileTimestampFromSnapshot(tileSnapshot->key, tileSnapshot.get(),
                                                                  targetQuantumIndex, targetPhysicalSeconds);
    }

    const std::uint64_t firstRetainedQuantum = sessionState.recordedQuanta.front().quantumIndex;
    const std::size_t startOffset = (tileQuantum + 1U > firstRetainedQuantum)
                                        ? static_cast<std::size_t>(tileQuantum + 1U - firstRetainedQuantum)
                                        : 0U;
    if (startOffset >= sessionState.recordedQuanta.size()) {
        return tileCache.tryAdvanceCleanTileTimestampFromSnapshot(tileSnapshot->key, tileSnapshot.get(),
                                                                  targetQuantumIndex, targetPhysicalSeconds);
    }

    StratifiedMatterVolumeTile workingTile = *tileSnapshot;
    detail::TileEventApplicationOverlay localOverlay{};
    StratifiedDirtyRegionMask combinedDirtyMask{};
    bool anyQuantumDirty = false;
    bool steppedAny = false;
    double maximumRelativeError = 0.0;
    std::size_t accumulatedDirtyBricks = 0U;
    world::CompensatedSum infiltratedSum{};
    world::CompensatedSum springSum{};
    world::CompensatedSum netFluidBoundarySum{};
    world::CompensatedSum solidifiedSum{};
    world::CompensatedSum landslideSum{};
    world::CompensatedSum deflatedSum{};
    world::CompensatedSum impactorSum{};
    std::uint64_t coseismicCollapsedCount = 0U;
    std::vector<CollapsedDebrisRecord> debrisRecords{};

    for (std::size_t index = startOffset; index < sessionState.recordedQuanta.size(); ++index) {
        const RecordedDaytimeQuantumEntry& recordedQuantum = sessionState.recordedQuanta[index];
        if (recordedQuantum.quantumIndex <= tileQuantum) {
            continue;
        }
        if (recordedQuantum.quantumIndex > targetQuantumIndex) {
            break;
        }
        detail::PendingTileEventApplications pending{};
        const StratifiedDaytimeStepParameters tileParameters = detail::buildRecordedQuantumTileDaytimeStepParameters(
            workingTile, relief, recordedQuantum, sessionState, false, workQueue, &localOverlay, pending);
        const StratifiedDaytimeStepReport report =
            advanceStratifiedDaytimeCouplingStep(workingTile.volume, workingTile.catalog, nullptr, tileParameters);
        steppedAny = true;
        maximumRelativeError = std::max(maximumRelativeError, report.maximumRelativeMassError);
        if (!report.stepAccepted) {
            return false;
        }
        for (const auto& bolideKey : pending.bolideCraterKeys) {
            localOverlay.appliedBolideCraterEvents.insert(bolideKey);
        }
        for (const auto& [seismicKey, peakAcceleration] : pending.seismicWavePeakAccelerations) {
            auto& localPeak = localOverlay.appliedSeismicWavePeakAccelerations[seismicKey];
            localPeak = std::max(localPeak, peakAcceleration);
        }
        if (report.dirtyRegionMask.hasAnyDirtyRegion) {
            anyQuantumDirty = true;
            mergeDirtyRegionMask(combinedDirtyMask, report.dirtyRegionMask);
            accumulatedDirtyBricks += report.dirtyRegionMask.dirtyVolumetricBricks.size();
            refreshStratifiedTileEnvelope(workingTile);
        }
        world::accumulate(infiltratedSum, report.infiltratedRainfallFluidMassKilograms +
                                              report.infiltratedSurfaceFlowFluidMassKilograms +
                                              report.lateralBankImbibedFluidMassKilograms);
        world::accumulate(springSum, report.springDischargedFluidMassKilograms);
        world::accumulate(netFluidBoundarySum,
                          detail::computeStepNetFluidBoundaryFluxKilograms(report.stepBoundaryFluxes));
        world::accumulate(solidifiedSum,
                          report.stepInternalPhaseTransfers.baseTransfers.solidifiedCarrierFluidMassKilograms);
        world::accumulate(landslideSum, report.landslideMovedSolidMassKilograms);
        world::accumulate(deflatedSum, report.aerodynamicDeflatedSolidMassKilograms);
        world::accumulate(impactorSum, report.impactorExcavatedSolidMassKilograms);
        coseismicCollapsedCount += report.coseismicCollapsedSpanCount;
        for (const auto& debris : report.collapsedDebrisRecords) {
            debrisRecords.push_back(debris);
        }
    }

    StratifiedTileDirtyBounds dirtyBounds{};
    bool committed = false;
    if (anyQuantumDirty) {
        dirtyBounds =
            detail::buildVisualAndCollisionDirtyBounds(tileSnapshot->volume, workingTile.volume, combinedDirtyMask);
        committed = tileCache.tryCommitSteppedVolumeFromSnapshot(tileSnapshot->key, tileSnapshot.get(),
                                                                 std::move(workingTile.volume), dirtyBounds,
                                                                 targetQuantumIndex, targetPhysicalSeconds);
    } else {
        committed = tileCache.tryAdvanceCleanTileTimestampFromSnapshot(tileSnapshot->key, tileSnapshot.get(),
                                                                       targetQuantumIndex, targetPhysicalSeconds);
    }
    if (!committed) {
        return false;
    }

    commitLocalEventOverlay(sessionState, localOverlay, aggregateOutcome);
    aggregateOutcome.steppedAnyTile = aggregateOutcome.steppedAnyTile || steppedAny;
    aggregateOutcome.maximumRelativeMassError =
        std::max(aggregateOutcome.maximumRelativeMassError, maximumRelativeError);
    if (anyQuantumDirty && dirtyBounds.hasVisualOrCollisionChange) {
        aggregateOutcome.anyTileMutated = true;
        ++aggregateOutcome.mutatedTileCount;
        aggregateOutcome.dirtyVolumetricBrickCount += accumulatedDirtyBricks;
    }
    aggregateOutcome.totalInfiltratedFluidMassKilograms += world::combined(infiltratedSum);
    aggregateOutcome.totalSpringDischargedFluidMassKilograms += world::combined(springSum);
    aggregateOutcome.totalNetFluidBoundaryFluxKilograms += world::combined(netFluidBoundarySum);
    aggregateOutcome.totalSolidifiedCarrierFluidMassKilograms += world::combined(solidifiedSum);
    aggregateOutcome.totalLandslideMovedSolidMassKilograms += world::combined(landslideSum);
    aggregateOutcome.totalAerodynamicDeflatedSolidMassKilograms += world::combined(deflatedSum);
    aggregateOutcome.totalImpactorExcavatedSolidMassKilograms += world::combined(impactorSum);
    aggregateOutcome.totalCoseismicCollapsedSpanCount += coseismicCollapsedCount;
    for (const auto& debris : debrisRecords) {
        aggregateOutcome.collapsedDebrisRecords.push_back(debris);
    }
    return true;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
