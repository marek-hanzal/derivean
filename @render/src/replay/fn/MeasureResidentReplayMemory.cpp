#include "replay/fn/MeasureResidentReplayMemory.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include <algorithm>

namespace derivean::render::simulation {

namespace {

std::size_t computePlanetStateHeapBytes(const derivean::simulation::planet::PlanetState& planetState) noexcept {
    const std::size_t doubleVectorCapacityCount =
        planetState.fluidDepthMeters.capacity() +
        planetState.bedrockElevationMeters.capacity() +
        planetState.momentumComponentX.capacity() +
        planetState.momentumComponentY.capacity() +
        planetState.momentumComponentZ.capacity() +
        planetState.depthTemperatureProduct.capacity() +
        planetState.temperatureKelvin.capacity() +
        planetState.solidFraction.capacity() +
        planetState.depthRateMetersPerSecond.capacity() +
        planetState.temperatureRateKelvinPerSecond.capacity() +
        planetState.outgoingLongwaveFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeRadiatedDepthTemperature.capacity() +
        planetState.incomingShortwaveFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeAbsorbedSolarDepthTemperature.capacity() +
        planetState.mantleTemperatureDeltaKelvin.capacity() +
        planetState.lowerMantleTemperatureDeltaKelvin.capacity() +
        planetState.broadUpperMantleDeltaKelvin.capacity() +
        planetState.crustThicknessMeters.capacity() +
        planetState.basalGeothermalFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeRadiogenicMantleDeltaKelvin.capacity() +
        planetState.cumulativeGeothermalDepthTemperature.capacity() +
        planetState.chemicalCrustThicknessMeters.capacity() +
        planetState.chemicalCrustMassKilogramsPerSquareMeter.capacity() +
        planetState.mantleSourceMassDeltaKilogramsPerSquareMeter.capacity() +
        planetState.mantleFelsicMassDeltaKilogramsPerSquareMeter.capacity() +
        planetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter.capacity() +
        planetState.upperMantleReplenishedFertileFraction.capacity() +
        planetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.capacity() +
        planetState.crustFelsicFraction.capacity() +
        planetState.crustAgeSeconds.capacity() +
        planetState.lithosphereThicknessMeters.capacity() +
        planetState.crustBulkDensityKilogramsPerCubicMeter.capacity() +
        planetState.asthenosphereLog10ViscosityPascalSeconds.capacity() +
        planetState.dynamicTopographyMeters.capacity() +
        planetState.isostaticElevationMeters.capacity();
    return doubleVectorCapacityCount * sizeof(double) +
           planetState.cellMaterialIdentifiers.capacity() *
               sizeof(derivean::simulation::material::MaterialIdentifier);
}

std::size_t computePlanetCellSnapshotMapBytes(
    const std::unordered_map<std::uint64_t, engine::gpu::CompactPlanetCellSnapshot>& snapshotMap
) noexcept {
    constexpr std::size_t kApproximateNodeBytes =
        sizeof(std::pair<const std::uint64_t, engine::gpu::CompactPlanetCellSnapshot>) + 2U * sizeof(void*);
    return snapshotMap.size() * kApproximateNodeBytes + snapshotMap.bucket_count() * sizeof(void*);
}

std::size_t computeMaterializationVectorBytes(
    const std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>>& domainStates,
    const std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>>& modificationCounts
) noexcept {
    return domainStates.capacity() * sizeof(std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>) +
           modificationCounts.capacity() * sizeof(std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>);
}

} // namespace

ResidentReplayMemoryAccounting computeResidentReplayMemoryAccounting(
    const SurfaceRegionPersistenceState& persistence
) noexcept {
    ResidentReplayMemoryAccounting accounting{};
    accounting.committedEventLedgerBytes =
        computeCommittedSimulationEventLedgerBytes(persistence.committedSimulationEvents);
    accounting.committedEventLogicalCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    accounting.committedEventRunCount = persistence.committedSimulationEvents.eventRuns.size();

    accounting.shiftHistoryBytes =
        persistence.activeRegionHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
        persistence.replayState.replayShifts.capacity() * sizeof(RecordedSurfaceShift);
    accounting.modificationHistoryBytes =
        persistence.activeRegionHistory.appliedModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification) +
        persistence.replayState.replayModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification);
    accounting.visitedRegionHistoryRecordBytes =
        persistence.visitedRegionHistories.capacity() * sizeof(VisitedSurfaceRegionHistory);
    for (const VisitedSurfaceRegionHistory& history : persistence.visitedRegionHistories) {
        accounting.shiftHistoryBytes += history.appliedShifts.capacity() * sizeof(RecordedSurfaceShift);
        accounting.modificationHistoryBytes +=
            history.appliedModifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification);
    }

    accounting.planetCellSnapshotBytes = computePlanetCellSnapshotMapBytes(persistence.recordedPlanetCellSnapshots);

    accounting.persistentModifiedSiteMetadataBytes =
        persistence.persistentModifiedSites.capacity() * sizeof(PersistentModifiedSurfaceSite);
    for (const PersistentModifiedSurfaceSite& site : persistence.persistentModifiedSites) {
        accounting.persistentModifiedSiteMetadataBytes +=
            site.modifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification) +
            computeCommittedSimulationEventLedgerBytes(site.archivedPreWarpEvents) +
            computeCommittedSimulationEventLedgerBytes(site.pendingOrbitalWarpEvents);
        accounting.persistentModifiedSiteHotSnapshotBytes +=
            site.evolvedSurfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.surfaceRegionCacheMetadataBytes =
        persistence.surfaceRegionCache.capacity() * sizeof(CachedSurfaceRegion) +
        computeMaterializationVectorBytes(
            persistence.pendingAsyncCacheCapture.departingSiteMaterializationStates,
            persistence.pendingAsyncCacheCapture.departingSiteMaterializedModificationCounts
        );
    for (const CachedSurfaceRegion& cachedRegion : persistence.surfaceRegionCache) {
        accounting.surfaceRegionCacheMetadataBytes += computeMaterializationVectorBytes(
            cachedRegion.savedSiteMaterializationStates,
            cachedRegion.savedSiteMaterializedModificationCounts
        );
        accounting.surfaceRegionCacheSnapshotBytes +=
            cachedRegion.surfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.rollbackAndBackupBytes =
        computeMaterializationVectorBytes(
            persistence.replayState.pendingSubmissionSnapshot.persistentSiteMaterializationStates,
            persistence.replayState.pendingSubmissionSnapshot.persistentSiteMaterializedModificationCounts
        ) +
        computeMaterializationVectorBytes(
            persistence.pendingFrameSubmissionSnapshot.persistentSiteMaterializationStates,
            persistence.pendingFrameSubmissionSnapshot.persistentSiteMaterializedModificationCounts
        ) +
        persistence.pendingFrameSubmissionSnapshot.persistentSitePendingOrbitalWarpEventCounts.capacity() *
            sizeof(std::uint64_t);

    const PlanetResetPersistenceBackup& resetBackup = persistence.pendingPlanetResetPersistenceBackup;
    accounting.rollbackAndBackupBytes +=
        computePlanetStateHeapBytes(resetBackup.savedCurrentPlanetState) +
        computeCommittedSimulationEventLedgerBytes(resetBackup.committedSimulationEvents) +
        computePlanetCellSnapshotMapBytes(resetBackup.recordedPlanetCellSnapshots) +
        resetBackup.visitedRegionHistories.capacity() * sizeof(VisitedSurfaceRegionHistory) +
        resetBackup.activeRegionHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
        resetBackup.activeRegionHistory.appliedModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification) +
        resetBackup.persistentModifiedSites.capacity() * sizeof(PersistentModifiedSurfaceSite) +
        resetBackup.surfaceRegionCache.capacity() * sizeof(CachedSurfaceRegion);
    for (const VisitedSurfaceRegionHistory& backupHistory : resetBackup.visitedRegionHistories) {
        accounting.rollbackAndBackupBytes +=
            backupHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
            backupHistory.appliedModifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification);
    }
    for (const PersistentModifiedSurfaceSite& backupSite : resetBackup.persistentModifiedSites) {
        accounting.rollbackAndBackupBytes +=
            backupSite.modifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification) +
            computeCommittedSimulationEventLedgerBytes(backupSite.archivedPreWarpEvents) +
            computeCommittedSimulationEventLedgerBytes(backupSite.pendingOrbitalWarpEvents);
        accounting.persistentModifiedSiteHotSnapshotBytes +=
            backupSite.evolvedSurfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }
    for (const CachedSurfaceRegion& backupCache : resetBackup.surfaceRegionCache) {
        accounting.rollbackAndBackupBytes += computeMaterializationVectorBytes(
            backupCache.savedSiteMaterializationStates,
            backupCache.savedSiteMaterializedModificationCounts
        );
        accounting.surfaceRegionCacheSnapshotBytes +=
            backupCache.surfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.totalReplayMetadataBytes =
        accounting.committedEventLedgerBytes +
        accounting.shiftHistoryBytes +
        accounting.modificationHistoryBytes +
        accounting.visitedRegionHistoryRecordBytes +
        accounting.planetCellSnapshotBytes +
        accounting.persistentModifiedSiteMetadataBytes +
        accounting.surfaceRegionCacheMetadataBytes +
        accounting.rollbackAndBackupBytes;
    accounting.totalResidentReplayBytes =
        accounting.totalReplayMetadataBytes +
        accounting.surfaceRegionCacheSnapshotBytes +
        accounting.persistentModifiedSiteHotSnapshotBytes;
    return accounting;
}

std::size_t computeRetainedShiftHistoryBytes(const SurfaceRegionPersistenceState& persistence) noexcept {
    return computeResidentReplayMemoryAccounting(persistence).totalReplayMetadataBytes;
}

} // namespace derivean::render::simulation
