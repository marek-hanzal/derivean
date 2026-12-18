// Cohesive engine tests (~770 lines) for Phase 4G-6j-b/4G-6o surface-flow paged seam flux history (255/256/257/1,024
// substeps), H06 atomic validate-before-mutate seam commits, H07 single-apply physical flux cursor & reverse-seam
// validation, H10 zero-interval RLE compression / shared immutable sealed pages / obligation-protected LRU eviction,
// Phase 4G-6p smooth cubic Hermite magma shoreline ramp, and Step-0 horizon magma-ocean continuity outside localFlow.
#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool checkDelayedSeamCatchUpAcross1024SubstepsAndLookupSemantics(const planetRun::Snapshot& world,
                                                                                      core::WorkQueue& workQueue) {
    using namespace surfaceFlowPatch;
    using namespace simulation::history;

    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);
    const glm::dvec3 siteB = glm::normalize(siteA + eastAxis * (128.0 / radiusMeters));
    const WorldSurfaceFlowTileKey keyB =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteB, radiusMeters);
    const auto descriptor = resolveSharedTileSeamDescriptor(keyA, keyB, radiusMeters);
    if (!descriptor) {
        return false;
    }

    PersistentSurfaceFlowStore store{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(store, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    LocalSurfaceFlowPatch deferredCopyA = store.tiles.at(keyA).patch;
    LocalSurfaceFlowPatch deferredCopyB = store.tiles.at(keyB).patch;
    const std::uint32_t side = deferredCopyA.gridSideCells;
    const WorldSurfaceFlowSeamKey seamKey = descriptor->seamKey;

    constexpr std::uint64_t totalSubsteps = 1'024U;
    constexpr std::uint64_t explicitZeroSubstep = 10U;
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> outgoingRecords;
    outgoingRecords.reserve(totalSubsteps);

    world::CompensatedSum expectedVolumeSum{};
    world::CompensatedSum expectedMassSum{};
    world::CompensatedSum expectedBulkEnthalpySum{};
    world::CompensatedSum expectedSkinEnthalpySum{};
    SurfaceFlowSeamFluxRecord substep256Copy{};

    for (std::uint64_t substep = 1U; substep <= totalSubsteps; ++substep) {
        SurfaceFlowSeamFluxRecord record{};
        record.canonicalSubstepIndex = substep;
        record.edgeVolumeFluxesCubicMeters.assign(side, 0.0);
        record.edgeMassFluxesKilograms.assign(side, 0.0);
        record.edgeBulkEnthalpyFluxesJoules.assign(side, 0.0);
        record.edgeSkinEnthalpyFluxesJoules.assign(side, 0.0);
        if (substep != explicitZeroSubstep) {
            const double waveSign = ((substep / 32U) % 2U == 0U) ? 1.0 : -1.0;
            const double slotVolume = waveSign * (0.015 + 0.0001 * static_cast<double>(substep % 64U));
            const double slotMass = slotVolume * 2'900.0;
            const double slotBulkEnthalpy = slotMass * 2.1e6;
            const double slotSkinEnthalpy = slotMass * (-4.5e4);
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                record.edgeVolumeFluxesCubicMeters[slot] = slotVolume;
                record.edgeMassFluxesKilograms[slot] = slotMass;
                record.edgeBulkEnthalpyFluxesJoules[slot] = slotBulkEnthalpy;
                record.edgeSkinEnthalpyFluxesJoules[slot] = slotSkinEnthalpy;
                world::accumulate(expectedVolumeSum, slotVolume);
                world::accumulate(expectedMassSum, slotMass);
                world::accumulate(expectedBulkEnthalpySum, slotBulkEnthalpy);
                world::accumulate(expectedSkinEnthalpySum, slotSkinEnthalpy);
            }
        }
        if (substep == 256U) {
            substep256Copy = record;
        }
        outgoingRecords.emplace_back(seamKey, std::move(record));
    }

    const auto commitResult = commitOutgoingDeferredOuterSeamFluxRecords(store, outgoingRecords);
    if (!commitResult) {
        return false;
    }

    // Verify identical duplicate (substep 256, seam) is accepted idempotently, while conflicting amounts are rejected.
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 1U> duplicatePair{
        {{seamKey, substep256Copy}}};
    const bool idempotentDuplicateAccepted =
        commitOutgoingDeferredOuterSeamFluxRecords(store, duplicatePair).has_value();

    SurfaceFlowSeamFluxRecord conflictingRecord = substep256Copy;
    conflictingRecord.edgeVolumeFluxesCubicMeters[0U] += 0.5;
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 1U> conflictingPair{
        {{seamKey, conflictingRecord}}};
    const bool conflictingDuplicateRejected =
        !commitOutgoingDeferredOuterSeamFluxRecords(store, conflictingPair).has_value();

    // Verify no-expected-flux, explicit-zero, available, pending, and coverage-error semantics.
    const WorldSurfaceFlowSeamKey unrelatedSeamKey{keyA, keyA};
    HistoryConsumerCursor probeCursor{};
    const SeamFluxLookupResult noExpectedLookup =
        lookupSeamFluxRecordWithCursor(store, unrelatedSeamKey, 1U, probeCursor);
    const SeamFluxLookupResult explicitZeroLookup =
        lookupSeamFluxRecordWithCursor(store, seamKey, explicitZeroSubstep, probeCursor, totalSubsteps);
    const SeamFluxLookupResult availableLookup =
        lookupSeamFluxRecordWithCursor(store, seamKey, 257U, probeCursor, totalSubsteps);
    const SeamFluxLookupResult pendingLookup =
        lookupSeamFluxRecordWithCursor(store, seamKey, totalSubsteps + 1U, probeCursor, totalSubsteps);
    const SeamFluxLookupResult missingTailCoverageLookup =
        lookupSeamFluxRecordWithCursor(store, seamKey, totalSubsteps + 1U, probeCursor, totalSubsteps + 1U);

    // Interior gap must explicitly report CoverageError.
    const WorldSurfaceFlowSeamKey gappedSeamKey{keyB, keyB};
    SurfaceFlowSeamFluxRecord gapRecordOne = substep256Copy;
    gapRecordOne.canonicalSubstepIndex = 1U;
    SurfaceFlowSeamFluxRecord gapRecordThree = substep256Copy;
    gapRecordThree.canonicalSubstepIndex = 3U;
    static_cast<void>(appendSeamFluxRecordChecked(store.seamFluxHistories[gappedSeamKey], gapRecordOne));
    static_cast<void>(appendSeamFluxRecordChecked(store.seamFluxHistories[gappedSeamKey], gapRecordThree));
    store.deferredOuterSeamKeys.insert(gappedSeamKey);
    HistoryConsumerCursor gapCursor{};
    const SeamFluxLookupResult interiorGapLookup =
        lookupSeamFluxRecordWithCursor(store, gappedSeamKey, 2U, gapCursor, 3U);

    const bool lookupSemanticsPassed =
        noExpectedLookup.status == SeamFluxLookupStatus::NoExpectedFlux &&
        explicitZeroLookup.status == SeamFluxLookupStatus::ExplicitZeroFlux && explicitZeroLookup.flux.valid() &&
        availableLookup.status == SeamFluxLookupStatus::AvailableFlux && availableLookup.flux.valid() &&
        pendingLookup.status == SeamFluxLookupStatus::PendingFlux &&
        missingTailCoverageLookup.status == SeamFluxLookupStatus::CoverageError &&
        interiorGapLookup.status == SeamFluxLookupStatus::CoverageError;

    // Sequential cursor catch-up across exact checkpoints 255, 256, 257, and 1,024 substeps.
    const auto& channel = store.seamFluxHistories.at(seamKey);
    HistoryConsumerCursor cursorA{.consumerIdentifier = 1U};
    HistoryConsumerCursor cursorB{.consumerIdentifier = 2U};
    world::CompensatedSum cumulativeVolumeA{};
    world::CompensatedSum cumulativeVolumeB{};
    world::CompensatedSum cumulativeMassA{};
    world::CompensatedSum cumulativeMassB{};
    world::CompensatedSum cumulativeBulkA{};
    world::CompensatedSum cumulativeBulkB{};
    world::CompensatedSum cumulativeSkinA{};
    world::CompensatedSum cumulativeSkinB{};
    bool checkpointsConserved = true;

    const std::array<std::uint64_t, 4U> checkpoints{255U, 256U, 257U, totalSubsteps};
    for (const std::uint64_t checkpoint : checkpoints) {
        const DeferredSeamReplayTotals batchA = applyOppositeSignSeamFluxHistoryToDeferredTile(
            deferredCopyA, *descriptor, false, channel, &cursorA, checkpoint);
        const DeferredSeamReplayTotals batchB = applyOppositeSignSeamFluxHistoryToDeferredTile(
            deferredCopyB, *descriptor, true, channel, &cursorB, checkpoint);
        world::accumulate(cumulativeVolumeA, batchA.appliedVolumeCubicMeters);
        world::accumulate(cumulativeVolumeB, batchB.appliedVolumeCubicMeters);
        world::accumulate(cumulativeMassA, batchA.appliedMassKilograms);
        world::accumulate(cumulativeMassB, batchB.appliedMassKilograms);
        world::accumulate(cumulativeBulkA, batchA.appliedBulkEnthalpyJoules);
        world::accumulate(cumulativeBulkB, batchB.appliedBulkEnthalpyJoules);
        world::accumulate(cumulativeSkinA, batchA.appliedSkinEnthalpyJoules);
        world::accumulate(cumulativeSkinB, batchB.appliedSkinEnthalpyJoules);

        checkpointsConserved &= cursorA.nextRecordIndex == checkpoint && cursorA.lastConsumedSubstep == checkpoint &&
                                cursorB.nextRecordIndex == checkpoint && cursorB.lastConsumedSubstep == checkpoint &&
                                std::abs(batchA.appliedVolumeCubicMeters + batchB.appliedVolumeCubicMeters) == 0.0 &&
                                std::abs(batchA.appliedMassKilograms + batchB.appliedMassKilograms) == 0.0 &&
                                std::abs(batchA.appliedBulkEnthalpyJoules + batchB.appliedBulkEnthalpyJoules) == 0.0 &&
                                std::abs(batchA.appliedSkinEnthalpyJoules + batchB.appliedSkinEnthalpyJoules) == 0.0;
    }

    const double expectedTotalVolume = world::combined(expectedVolumeSum);
    const double expectedTotalMass = world::combined(expectedMassSum);
    const double expectedTotalBulk = world::combined(expectedBulkEnthalpySum);
    const double expectedTotalSkin = world::combined(expectedSkinEnthalpySum);
    const bool zeroRemainingDebt =
        cursorA.nextRecordIndex == channel.size() && cursorB.nextRecordIndex == channel.size() &&
        std::abs(world::combined(cumulativeVolumeB) - expectedTotalVolume) < 1.0e-10 &&
        std::abs(world::combined(cumulativeMassB) - expectedTotalMass) < 1.0e-6 &&
        std::abs(world::combined(cumulativeBulkB) - expectedTotalBulk) < 1.0 &&
        std::abs(world::combined(cumulativeSkinB) - expectedTotalSkin) < 1.0 &&
        std::abs(world::combined(cumulativeVolumeA) + world::combined(cumulativeVolumeB)) == 0.0;

    // Past history remains readable via findSubstep across all pages after catch-up.
    bool pastHistoryReadable = channel.size() == totalSubsteps && channel.pageCount() >= 8U;
    const std::array<std::uint64_t, 5U> historicalSubsteps{1U, 255U, 256U, 257U, totalSubsteps};
    for (const std::uint64_t historicalSubstep : historicalSubsteps) {
        const SurfaceFlowSeamFluxView located = channel.findSubstep(historicalSubstep);
        pastHistoryReadable &= located.valid() && located.canonicalSubstepIndex == historicalSubstep;
    }

    // H06 + H07 + H10 regressions (atomic last-seam rejection, single-apply cursor, RLE/shared-page/eviction).
    const auto computeTotalTileVolumeCubicMeters = [](const LocalSurfaceFlowPatch& patch) noexcept -> double {
        const double cellArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
        world::CompensatedSum sum{};
        for (const auto& cell : patch.state.cells) {
            world::accumulate(sum, cell.mobileDepthMeters * cellArea);
        }
        return world::combined(sum);
    };
    const auto makeSessionHistory = [](std::uint64_t sourceRunIdentity, std::uint64_t sourceMatterRevision) {
        SurfaceFlowSeamFluxHistoryChannel history{};
        history.setSessionIdentity(sourceRunIdentity, sourceMatterRevision);
        return history;
    };
    const auto makeUniformSeamFluxRecord = [&](std::uint64_t substep, double totalVolumeCubicMeters) {
        SurfaceFlowSeamFluxRecord record{};
        record.canonicalSubstepIndex = substep;
        record.edgeSlotCount = side;
        record.isExplicitZero = (totalVolumeCubicMeters == 0.0);
        if (!record.isExplicitZero) {
            const double slotVolume = totalVolumeCubicMeters / static_cast<double>(side);
            const double slotMass = slotVolume * 2'900.0;
            const double slotBulk = slotMass * 2.1e6;
            const double slotSkin = slotMass * (-4.0e4);
            record.edgeVolumeFluxesCubicMeters.assign(side, slotVolume);
            record.edgeMassFluxesKilograms.assign(side, slotMass);
            record.edgeBulkEnthalpyFluxesJoules.assign(side, slotBulk);
            record.edgeSkinEnthalpyFluxesJoules.assign(side, slotSkin);
        }
        return record;
    };

    const glm::dvec3 siteC = glm::normalize(siteA + southAxis * (128.0 / radiusMeters));
    const WorldSurfaceFlowTileKey keyC =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteC, radiusMeters);
    const auto secondDescriptor = resolveSharedTileSeamDescriptor(keyA, keyC, radiusMeters);
    if (!secondDescriptor) {
        return false;
    }
    const WorldSurfaceFlowSeamKey firstSeamKey =
        seamKey < secondDescriptor->seamKey ? seamKey : secondDescriptor->seamKey;
    const WorldSurfaceFlowSeamKey lastSeamKey =
        seamKey < secondDescriptor->seamKey ? secondDescriptor->seamKey : seamKey;

    // H06: Conflict on the LAST seam in commitPreparedPersistentSurfaceFlowDomain &
    // archivePreparedSurfaceFlowDomainIntoStore leaves completedCanonicalSubsteps, tiles, archivedTiles, and earlier
    // seams 100% untouched; fixed retry matches clean run.
    PersistentSurfaceFlowStore h06Store{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(h06Store, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    h06Store.tiles.at(keyA).patch.completedCanonicalSubsteps = 1U;
    h06Store.completedCanonicalSubsteps = 1U;
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 2U> baselineH06Seams{{
        {firstSeamKey, makeUniformSeamFluxRecord(1U, 0.5)},
        {lastSeamKey, makeUniformSeamFluxRecord(1U, 1.0)},
    }};
    if (!commitOutgoingDeferredOuterSeamFluxRecords(h06Store, baselineH06Seams).has_value()) {
        return false;
    }
    PersistentSurfaceFlowStore h06CleanReference = h06Store;

    // Multi-record commitOutgoingDeferredOuterSeamFluxRecords with conflict on last entry must not leak entry 0.
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 2U> conflictingOutgoingBatch{{
        {firstSeamKey, makeUniformSeamFluxRecord(2U, 0.75)},
        {lastSeamKey, makeUniformSeamFluxRecord(1U, 2.0)},
    }};
    const bool outgoingLastConflictRejected =
        !commitOutgoingDeferredOuterSeamFluxRecords(h06Store, conflictingOutgoingBatch).has_value() &&
        h06Store.seamFluxHistories.at(firstSeamKey).size() == 1U &&
        h06Store.seamFluxHistories.at(lastSeamKey).size() == 1U;

    PreparedSurfaceFlowDomain conflictingPrepared{};
    conflictingPrepared.activeTileKey = keyA;
    LocalSurfaceFlowPatch preparedTileA = h06Store.tiles.at(keyA).patch;
    preparedTileA.completedCanonicalSubsteps = 2U;
    conflictingPrepared.tiles.push_back(preparedTileA);
    SurfaceFlowSeamFluxHistoryChannel firstPreparedHistory = h06Store.seamFluxHistories.at(firstSeamKey);
    static_cast<void>(appendSeamFluxRecordChecked(firstPreparedHistory, makeUniformSeamFluxRecord(2U, 0.75)));
    SurfaceFlowSeamFluxHistoryChannel conflictingLastHistory =
        makeSessionHistory(h06Store.sourceRunIdentity, h06Store.sourceMatterRevision);
    static_cast<void>(appendSeamFluxRecordChecked(conflictingLastHistory, makeUniformSeamFluxRecord(1U, 2.0)));
    conflictingPrepared.seamFluxHistories.emplace(firstSeamKey, firstPreparedHistory);
    conflictingPrepared.seamFluxHistories.emplace(lastSeamKey, conflictingLastHistory);

    const bool archiveConflictRejectedCleanly =
        !archivePreparedSurfaceFlowDomainIntoStore(h06Store, conflictingPrepared).has_value() &&
        h06Store.archivedTiles.empty() && h06Store.seamFluxHistories.at(firstSeamKey).size() == 1U &&
        h06Store.seamFluxHistories.at(lastSeamKey).size() == 1U;

    const auto rejectedCommit =
        commitPreparedPersistentSurfaceFlowDomain(h06Store, std::move(conflictingPrepared), &workQueue, &world);
    const SurfaceFlowSeamFluxView lastSeamSubstep1AfterReject =
        h06Store.seamFluxHistories.at(lastSeamKey).findSubstep(1U);
    const bool commitLastConflictPreservedState =
        !rejectedCommit.has_value() && h06Store.tiles.at(keyA).patch.completedCanonicalSubsteps == 1U &&
        h06Store.completedCanonicalSubsteps == 1U && h06Store.seamFluxHistories.at(firstSeamKey).size() == 1U &&
        h06Store.seamFluxHistories.at(lastSeamKey).size() == 1U && lastSeamSubstep1AfterReject.valid() &&
        std::abs(lastSeamSubstep1AfterReject.edgeVolumeFluxesCubicMeters[0U] * static_cast<double>(side) - 1.0) <
            1.0e-12;

    // Retry fixed commit against both h06Store (after rejection) and untouched h06CleanReference: must match cleanly.
    const auto buildValidPrepared = [&](const PersistentSurfaceFlowStore& baseStore) {
        PreparedSurfaceFlowDomain valid{};
        valid.activeTileKey = keyA;
        LocalSurfaceFlowPatch tileCopy = baseStore.tiles.at(keyA).patch;
        tileCopy.completedCanonicalSubsteps = 2U;
        valid.tiles.push_back(std::move(tileCopy));
        SurfaceFlowSeamFluxHistoryChannel firstHist = baseStore.seamFluxHistories.at(firstSeamKey);
        static_cast<void>(appendSeamFluxRecordChecked(firstHist, makeUniformSeamFluxRecord(2U, 0.75)));
        SurfaceFlowSeamFluxHistoryChannel lastHist = baseStore.seamFluxHistories.at(lastSeamKey);
        static_cast<void>(appendSeamFluxRecordChecked(lastHist, makeUniformSeamFluxRecord(2U, 1.25)));
        valid.seamFluxHistories.emplace(firstSeamKey, std::move(firstHist));
        valid.seamFluxHistories.emplace(lastSeamKey, std::move(lastHist));
        return valid;
    };
    const bool fixedRetryMatchesCleanRun =
        commitPreparedPersistentSurfaceFlowDomain(h06Store, buildValidPrepared(h06Store), &workQueue, &world)
            .has_value() &&
        commitPreparedPersistentSurfaceFlowDomain(h06CleanReference, buildValidPrepared(h06CleanReference), &workQueue,
                                                  &world)
            .has_value() &&
        h06Store.tiles.at(keyA).patch.completedCanonicalSubsteps ==
            h06CleanReference.tiles.at(keyA).patch.completedCanonicalSubsteps &&
        h06Store.seamFluxHistories.at(firstSeamKey).size() ==
            h06CleanReference.seamFluxHistories.at(firstSeamKey).size() &&
        h06Store.seamFluxHistories.at(lastSeamKey).size() == h06CleanReference.seamFluxHistories.at(lastSeamKey).size();
    const bool h06Passed = outgoingLastConflictRejected && archiveConflictRejectedCleanly &&
                           commitLastConflictPreservedState && fixedRetryMatchesCleanRun;

    // H07: Repeating applyCommittedDeferredOuterSeamFluxesForSubstep on the same substep yields exact +1 m^3 (NEVER
    // +2 m^3), inspector lookups never shift physical state, archive/restore preserves watermark, interior gaps fail,
    // and malformed reverse-orientation replay leaves cursor and cells intact for repair.
    PersistentSurfaceFlowStore h07Store{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(h07Store, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    const auto computeCoupledStateVolumeCubicMeters = [](const simulation::surfaceFlow::SurfaceFlowState& state,
                                                         double cellSizeMeters) noexcept -> double {
        const double cellArea = cellSizeMeters * cellSizeMeters;
        world::CompensatedSum sum{};
        for (const auto& cell : state.cells) {
            world::accumulate(sum, cell.mobileDepthMeters * cellArea);
        }
        return world::combined(sum);
    };
    LocalSurfaceFlowPatch receiverPatch = h07Store.tiles.at(keyB).patch;
    const std::array<LocalSurfaceFlowPatch*, 1U> receiverTiles{&receiverPatch};
    const auto baseClock = world.sample->time.elapsedSeconds.toSimulationClock();
    if (!assembleCoupledSurfaceFlowDomain(h07Store, receiverTiles, baseClock, &workQueue).has_value()) {
        return false;
    }
    const double initialReceiverVolume =
        computeCoupledStateVolumeCubicMeters(h07Store.coupledStateBuffer, receiverPatch.cellSpacingMeters);
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 1U> unitVolumeSeam{{
        {seamKey, makeUniformSeamFluxRecord(1U, 1.0)},
    }};
    if (!commitOutgoingDeferredOuterSeamFluxRecords(h07Store, unitVolumeSeam).has_value()) {
        return false;
    }
    h07Store.tileLastKnownCompletedSubsteps[keyA] = 1U;
    std::vector<std::uint8_t> consumedMasks;
    std::vector<double> deferredVolumes;
    const auto firstApply = applyCommittedDeferredOuterSeamFluxesForSubstep(
        h07Store, receiverTiles, h07Store.cachedCoupledDomainLayout, h07Store.cachedCoupledDomainGraph,
        h07Store.coupledStateBuffer, h07Store.coupledSkinTemperaturesBuffer, 1U, consumedMasks, deferredVolumes);
    const double volumeAfterFirstApply =
        computeCoupledStateVolumeCubicMeters(h07Store.coupledStateBuffer, receiverPatch.cellSpacingMeters);
    const auto repeatApply = applyCommittedDeferredOuterSeamFluxesForSubstep(
        h07Store, receiverTiles, h07Store.cachedCoupledDomainLayout, h07Store.cachedCoupledDomainGraph,
        h07Store.coupledStateBuffer, h07Store.coupledSkinTemperaturesBuffer, 1U, consumedMasks, deferredVolumes);
    const double volumeAfterRepeatApply =
        computeCoupledStateVolumeCubicMeters(h07Store.coupledStateBuffer, receiverPatch.cellSpacingMeters);
    HistoryConsumerCursor inspectorCursor{.consumerIdentifier = 99U};
    const SeamFluxLookupResult inspectorRead =
        lookupSeamFluxRecordWithCursor(h07Store, seamKey, 1U, inspectorCursor, 1U);
    const SurfaceFlowSeamApplicationKey receiverApplyKey{
        .sourceRunIdentity = h07Store.sourceRunIdentity,
        .sourceMatterRevision = h07Store.sourceMatterRevision,
        .receiverTileKey = keyB,
        .seamKey = seamKey,
    };
    const bool singleApplyConserved = firstApply.has_value() && repeatApply.has_value() &&
                                      std::abs((volumeAfterFirstApply - initialReceiverVolume) - 1.0) < 1.0e-9 &&
                                      std::abs(volumeAfterRepeatApply - volumeAfterFirstApply) == 0.0 &&
                                      deferredVolumes.size() == 1U && std::abs(deferredVolumes[0U]) == 0.0 &&
                                      inspectorRead.status == SeamFluxLookupStatus::AvailableFlux &&
                                      h07Store.seamLastPhysicallyAppliedSubsteps.at(receiverApplyKey) == 1U;

    // Archive/restore preserves the per-(run, revision, receiver, seam) physical apply watermark.
    receiverPatch.completedCanonicalSubsteps = 1U;
    h07Store.archivedTiles[keyB] = archiveLocalSurfaceFlowPatch(receiverPatch, 1U, &h07Store);
    h07Store.tiles.erase(keyB);
    h07Store.seamLastPhysicallyAppliedSubsteps.clear();
    bool restoredInserted = false;
    auto restoredEntry = acquireOrRestoreSurfaceFlowTileEntry(h07Store, world, keyB, baseClock, radiusMeters,
                                                              &workQueue, restoredInserted);
    if (!restoredEntry) {
        return false;
    }
    LocalSurfaceFlowPatch& restoredReceiver = **restoredEntry;
    const std::array<LocalSurfaceFlowPatch*, 1U> restoredTiles{&restoredReceiver};
    if (!assembleCoupledSurfaceFlowDomain(h07Store, restoredTiles, baseClock, &workQueue).has_value()) {
        return false;
    }
    const double volumeBeforeRestoredRepeat =
        computeCoupledStateVolumeCubicMeters(h07Store.coupledStateBuffer, restoredReceiver.cellSpacingMeters);
    const auto restoredRepeat = applyCommittedDeferredOuterSeamFluxesForSubstep(
        h07Store, restoredTiles, h07Store.cachedCoupledDomainLayout, h07Store.cachedCoupledDomainGraph,
        h07Store.coupledStateBuffer, h07Store.coupledSkinTemperaturesBuffer, 1U, consumedMasks, deferredVolumes);
    const bool archiveRestoredWatermark =
        restoredRepeat.has_value() && h07Store.seamLastPhysicallyAppliedSubsteps.at(receiverApplyKey) == 1U &&
        std::abs(computeCoupledStateVolumeCubicMeters(h07Store.coupledStateBuffer, restoredReceiver.cellSpacingMeters) -
                 volumeBeforeRestoredRepeat) == 0.0;

    // Gap inside completed producer interval [1..3] fails with explicit error rather than silently applying zero.
    h07Store.tileLastKnownCompletedSubsteps[keyA] = 3U;
    static_cast<void>(
        appendSeamFluxRecordChecked(h07Store.seamFluxHistories[seamKey], makeUniformSeamFluxRecord(3U, 1.0)));
    const bool gapInCompletedIntervalRejected =
        !applyCommittedDeferredOuterSeamFluxesForSubstep(
             h07Store, restoredTiles, h07Store.cachedCoupledDomainLayout, h07Store.cachedCoupledDomainGraph,
             h07Store.coupledStateBuffer, h07Store.coupledSkinTemperaturesBuffer, 2U, consumedMasks, deferredVolumes)
             .has_value();

    // Malformed reverse-orientation flux record in applyOppositeSignSeamFluxHistoryToDeferredTile leaves cursor & cells
    // untouched so repaired replay succeeds identically (and NaN skin enthalpy is rejected at write time too).
    WorldSurfaceFlowSeamDescriptor reverseDescriptor = *descriptor;
    reverseDescriptor.reverseSecondTileSlotOrder = true;
    SurfaceFlowSeamFluxHistoryChannel corruptChannel =
        makeSessionHistory(h07Store.sourceRunIdentity, h07Store.sourceMatterRevision);
    static_cast<void>(appendSeamFluxRecordChecked(corruptChannel, makeUniformSeamFluxRecord(1U, 0.5)));
    SurfaceFlowSeamFluxRecord nanRecord = makeUniformSeamFluxRecord(2U, 0.5);
    nanRecord.edgeSkinEnthalpyFluxesJoules[side - 1U] = std::numeric_limits<double>::quiet_NaN();
    const bool nonFiniteWriteRejected = !appendSeamFluxRecordChecked(corruptChannel, nanRecord).has_value();
    SurfaceFlowSeamFluxRecord mismatchedSlotRecord{};
    mismatchedSlotRecord.canonicalSubstepIndex = 2U;
    mismatchedSlotRecord.edgeSlotCount = side / 2U;
    mismatchedSlotRecord.edgeVolumeFluxesCubicMeters.assign(side / 2U, 0.5 / static_cast<double>(side / 2U));
    mismatchedSlotRecord.edgeMassFluxesKilograms.assign(side / 2U, 1'450.0 / static_cast<double>(side / 2U));
    mismatchedSlotRecord.edgeBulkEnthalpyFluxesJoules.assign(side / 2U, 1.0e6);
    mismatchedSlotRecord.edgeSkinEnthalpyFluxesJoules.assign(side / 2U, -1.0e4);
    static_cast<void>(appendSeamFluxRecordChecked(corruptChannel, mismatchedSlotRecord));
    LocalSurfaceFlowPatch replayTile = h07Store.tiles.at(keyB).patch;
    LocalSurfaceFlowPatch referenceTile = replayTile;
    HistoryConsumerCursor replayCursor{.consumerIdentifier = 7U};
    const DeferredSeamReplayTotals corruptReplay = applyOppositeSignSeamFluxHistoryToDeferredTile(
        replayTile, reverseDescriptor, true, corruptChannel, &replayCursor, 2U);
    const std::size_t cursorIndexAfterCorruptReplay = replayCursor.nextRecordIndex;
    const double volumeAfterCorruptReplay = computeTotalTileVolumeCubicMeters(replayTile);
    SurfaceFlowSeamFluxHistoryChannel repairedChannel =
        makeSessionHistory(h07Store.sourceRunIdentity, h07Store.sourceMatterRevision);
    static_cast<void>(appendSeamFluxRecordChecked(repairedChannel, makeUniformSeamFluxRecord(1U, 0.5)));
    static_cast<void>(appendSeamFluxRecordChecked(repairedChannel, makeUniformSeamFluxRecord(2U, 0.5)));
    const DeferredSeamReplayTotals resumedReplay = applyOppositeSignSeamFluxHistoryToDeferredTile(
        replayTile, reverseDescriptor, true, repairedChannel, &replayCursor, 2U);
    HistoryConsumerCursor cleanReplayCursor{.consumerIdentifier = 8U};
    const DeferredSeamReplayTotals cleanReplay = applyOppositeSignSeamFluxHistoryToDeferredTile(
        referenceTile, reverseDescriptor, true, repairedChannel, &cleanReplayCursor, 2U);
    const bool reverseValidationAtomic =
        nonFiniteWriteRejected && !corruptReplay.valid && corruptReplay.invalidCanonicalSubstepIndex == 2U &&
        cursorIndexAfterCorruptReplay == 1U && replayCursor.nextRecordIndex == 2U && resumedReplay.valid &&
        cleanReplay.valid &&
        std::abs(volumeAfterCorruptReplay - (computeTotalTileVolumeCubicMeters(h07Store.tiles.at(keyB).patch) + 0.5)) <
            1.0e-9 &&
        std::abs(computeTotalTileVolumeCubicMeters(replayTile) - computeTotalTileVolumeCubicMeters(referenceTile)) <
            1.0e-9;
    const bool h07Passed =
        singleApplyConserved && archiveRestoredWatermark && gapInCompletedIntervalRejected && reverseValidationAtomic;

    // H10: 1,000 contiguous explicit-zero substeps RLE-compress to 1 entry / 0 heap payload doubles while preserving
    // zero/pending/gap semantics; sealed pages are shared read-only with delta-only merge and identity guard; LRU cache
    // eviction past maximumArchivedTiles never drops unconsumed deferred outer-seam obligations.
    SurfaceFlowSeamFluxHistoryChannel zeroRunChannel =
        makeSessionHistory(world.runIdentity, world.sample->matter->fields->revision);
    for (std::uint64_t substep = 1U; substep <= 1'000U; ++substep) {
        static_cast<void>(appendSeamFluxRecordChecked(zeroRunChannel, makeUniformSeamFluxRecord(substep, 0.0)));
    }
    const bool zeroRleCompact = zeroRunChannel.size() == 1'000U && zeroRunChannel.entryCount() == 1U &&
                                zeroRunChannel.allocatedPayloadDoubleCount() == 0U;
    PersistentSurfaceFlowStore h10Store{};
    synchronizePersistentSurfaceFlowStoreSession(h10Store, world.runIdentity, world.sample->matter->fields->revision);
    h10Store.seamFluxHistories[seamKey] = zeroRunChannel;
    h10Store.deferredOuterSeamKeys.insert(seamKey);
    h10Store.seamFirstMandatorySubsteps[seamKey] = 1U;
    HistoryConsumerCursor zeroRleCursor{};
    const auto zeroMidLookup = lookupSeamFluxRecordWithCursor(h10Store, seamKey, 500U, zeroRleCursor, 1'000U);
    const auto zeroPendingLookup = lookupSeamFluxRecordWithCursor(h10Store, seamKey, 1'001U, zeroRleCursor, 1'000U);
    static_cast<void>(
        appendSeamFluxRecordChecked(h10Store.seamFluxHistories[seamKey], makeUniformSeamFluxRecord(1'002U, 0.0)));
    const auto zeroGapLookup = lookupSeamFluxRecordWithCursor(h10Store, seamKey, 1'001U, zeroRleCursor, 1'002U);
    const bool zeroRleSemanticsPreserved = zeroRleCompact &&
                                           zeroMidLookup.status == SeamFluxLookupStatus::ExplicitZeroFlux &&
                                           zeroPendingLookup.status == SeamFluxLookupStatus::PendingFlux &&
                                           zeroGapLookup.status == SeamFluxLookupStatus::CoverageError;

    // Shared immutable sealed pages + exclusive tail + session identity check on merge.
    PersistentSurfaceFlowStore h10ShareStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(h10ShareStore, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    SurfaceFlowSeamFluxHistoryChannel& sharedSource = h10ShareStore.seamFluxHistories[seamKey];
    sharedSource.setSessionIdentity(h10ShareStore.sourceRunIdentity, h10ShareStore.sourceMatterRevision);
    for (std::uint64_t substep = 1U; substep <= 260U; ++substep) {
        static_cast<void>(appendSeamFluxRecordChecked(sharedSource, makeUniformSeamFluxRecord(substep, 0.25)));
    }
    h10ShareStore.deferredOuterSeamKeys.insert(seamKey);
    ArchivedSurfaceFlowDomainBundle extractedBundle =
        extractArchivedSurfaceFlowDomainBundle(h10ShareStore, keyA, radiusMeters);
    auto bundleHistoryIterator = extractedBundle.seamFluxHistories.find(seamKey);
    bool sharedSealedPagesAndDeltaMerge = bundleHistoryIterator != extractedBundle.seamFluxHistories.end() &&
                                          bundleHistoryIterator->second.sharesSealedPageWith(sharedSource, 0U);
    if (sharedSealedPagesAndDeltaMerge) {
        static_cast<void>(
            appendSeamFluxRecordChecked(bundleHistoryIterator->second, makeUniformSeamFluxRecord(261U, 0.25)));
        const bool exclusiveTailDidNotMutateStore = sharedSource.size() == 260U;
        const bool deltaMergedCleanly = sharedSource.mergeFrom(bundleHistoryIterator->second).has_value() &&
                                        sharedSource.size() == 261U &&
                                        bundleHistoryIterator->second.sharesSealedPageWith(sharedSource, 0U);
        SurfaceFlowSeamFluxHistoryChannel mismatchedRunChannel =
            makeSessionHistory(h10ShareStore.sourceRunIdentity + 1U, h10ShareStore.sourceMatterRevision);
        static_cast<void>(appendSeamFluxRecordChecked(mismatchedRunChannel, makeUniformSeamFluxRecord(262U, 0.25)));
        const bool mismatchedIdentityRejected = !sharedSource.mergeFrom(mismatchedRunChannel).has_value();
        sharedSealedPagesAndDeltaMerge =
            exclusiveTailDidNotMutateStore && deltaMergedCleanly && mismatchedIdentityRejected;
    }

    // LRU cache eviction past maximumArchivedTiles preserves unconsumed deferred outer-seam obligations.
    PersistentSurfaceFlowStore h10EvictStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(h10EvictStore, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    h10EvictStore.maximumArchivedTiles = 1U;
    const std::array<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>, 1U> obligationRecord{{
        {seamKey, makeUniformSeamFluxRecord(1U, 1.0)},
    }};
    if (!commitOutgoingDeferredOuterSeamFluxRecords(h10EvictStore, obligationRecord).has_value()) {
        return false;
    }
    h10EvictStore.seamPendingReceiverMasks[seamKey] = 0x03U;
    h10EvictStore.tileLastKnownCompletedSubsteps[keyA] = 1U;
    // Evict keyA/keyB from hot and cold caches by keeping only a distant unrelated protected tile.
    const glm::dvec3 distantSite = glm::normalize(siteA + eastAxis * (10'000.0 / radiusMeters));
    const WorldSurfaceFlowTileKey distantKey = quantizeWorldSurfaceFlowTileKey(
        world.runIdentity, world.sample->matter->fields->revision, distantSite, radiusMeters);
    h10EvictStore.activeTileKey = distantKey;
    evictAndArchiveOldestTilesAboveLimit(h10EvictStore, true, 0U, distantKey, radiusMeters);
    const bool obligationSurvivedEviction =
        !h10EvictStore.tiles.contains(keyA) && !h10EvictStore.tiles.contains(keyB) &&
        !h10EvictStore.archivedTiles.contains(keyA) && !h10EvictStore.archivedTiles.contains(keyB) &&
        h10EvictStore.seamFluxHistories.contains(seamKey) && h10EvictStore.seamFluxHistories.at(seamKey).size() == 1U;
    const bool h10Passed = zeroRleSemanticsPreserved && sharedSealedPagesAndDeltaMerge && obligationSurvivedEviction;

    std::printf("  [4G-6j-b/6o seam-1024] records=%zu pages=%zu dupOk=%d conflictRej=%d lookupOk=%d checkpointsOk=%d "
                "zeroDebt=%d pastReadable=%d h06=%d h07=%d h10=%d\n",
                channel.size(), channel.pageCount(), idempotentDuplicateAccepted ? 1 : 0,
                conflictingDuplicateRejected ? 1 : 0, lookupSemanticsPassed ? 1 : 0, checkpointsConserved ? 1 : 0,
                zeroRemainingDebt ? 1 : 0, pastHistoryReadable ? 1 : 0, h06Passed ? 1 : 0, h07Passed ? 1 : 0,
                h10Passed ? 1 : 0);
    return idempotentDuplicateAccepted && conflictingDuplicateRejected && lookupSemanticsPassed &&
           checkpointsConserved && zeroRemainingDebt && pastHistoryReadable && h06Passed && h07Passed && h10Passed;
}

[[nodiscard]] inline bool checkStepZeroHorizonMagmaContinuityOutsideLocalFlowDisc(const planetRun::Snapshot& world,
                                                                                  core::WorkQueue& workQueue) {
    using namespace surfaceExplorer;
    using namespace surfaceFlowPatch;

    // 1. Direct physical verification on Step-0 molten cell (chilled 10 mm skin 1,455 K < forsterite solidus 1,622 K,
    //    liquidus 2,163 K, liquidMassFraction 0.86 > percolation 0.40, mobileDepth 1,000 m).
    const double resolvedMoltenBulkKelvin =
        resolveAuthoritativeMoltenBulkTemperatureKelvin(1'455.0, 1'622.0, 2'163.0, 1'000.0, 0.86, 0.40);
    const MagmaOceanCrustQuery stepZeroPhotometricQuery{
        .surfaceDirectionUnit = {1.0, 0.0, 0.0},
        .planetRadiusMeters = 6'371'000.0,
        .bulkTemperatureKelvin = resolvedMoltenBulkKelvin,
        .solidusTemperatureKelvin = 1'622.0,
        .liquidusTemperatureKelvin = 2'163.0,
        .mobileDepthMeters = 1'000.0,
        .liquidMassFraction = 0.86,
        .meltPercolationThreshold = 0.40,
        .elapsedSeconds = 0.0,
        .filterWidthMeters = 0.25,
        .worldCrustSeed = 42U,
        .hasNearbyMoltenFluid = true,
        .photometricAreaAverageOnly = true,
    };
    const MagmaOceanCrustSample stepZeroPhotometricSample =
        evaluateMagmaOceanCrust(stepZeroPhotometricQuery, {0.10f, 0.09f, 0.08f});

    // Cold solid rock control AND cold 268 K granite cap over deep 0.86 partial melt must both stay 100% unmodified.
    const double resolvedColdKelvin =
        resolveAuthoritativeMoltenBulkTemperatureKelvin(290.0, 1'622.0, 2'163.0, 0.0, 0.0, 0.40);
    const double resolvedColdGraniteCapKelvin =
        resolveAuthoritativeMoltenBulkTemperatureKelvin(268.0, 1'622.0, 2'163.0, 1'000.0, 0.86, 0.40);
    const glm::vec3 coldBaseAlbedo{0.18f, 0.16f, 0.14f};
    const MagmaOceanCrustSample coldRockSample = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = {1.0, 0.0, 0.0},
            .planetRadiusMeters = 6'371'000.0,
            .bulkTemperatureKelvin = resolvedColdKelvin,
            .solidusTemperatureKelvin = 1'622.0,
            .liquidusTemperatureKelvin = 2'163.0,
            .mobileDepthMeters = 0.0,
            .liquidMassFraction = 0.0,
            .meltPercolationThreshold = 0.40,
            .worldCrustSeed = 42U,
            .hasNearbyMoltenFluid = false,
        },
        coldBaseAlbedo);
    const bool coldUnmodified =
        resolvedColdKelvin == 290.0 && resolvedColdGraniteCapKelvin == 268.0 &&
        coldRockSample.crustActivityWeight == 0.0f && coldRockSample.elevationDeltaMeters == 0.0 &&
        coldRockSample.surfaceTemperatureKelvin == 290.0f && coldRockSample.matteAlbedoRgb == coldBaseAlbedo;

    // Smooth cubic Hermite shoreline ramp across [800 K, 1,050 K]: Seed 42 Step-0 1,200.4 K skin at 1.75 GPa
    // (solidus 1,584 K, liquidus 2,125 K) reaches full molten bulk, 268 K cap stays 0.0 delta, and 799 -> 850 ->
    // 925 -> 1000 -> 1051 K transitions smoothly and strictly monotonically without any shoreline cliff.
    constexpr double highPressureSolidusKelvin = 1'584.0;
    constexpr double highPressureLiquidusKelvin = 2'125.0;
    constexpr double expectedHighPressureBulkKelvin =
        highPressureSolidusKelvin + 0.86 * (highPressureLiquidusKelvin - highPressureSolidusKelvin);
    const double resolvedSeed42CoolSkinKelvin = resolveAuthoritativeMoltenBulkTemperatureKelvin(
        1'200.4, highPressureSolidusKelvin, highPressureLiquidusKelvin, 1'000.0, 0.86, 0.40);
    constexpr std::array<double, 5U> rampProbeSkinsKelvin{799.0, 850.0, 925.0, 1'000.0, 1'051.0};
    std::array<double, 5U> rampResolvedKelvin{};
    for (std::size_t probeIndex = 0U; probeIndex < rampProbeSkinsKelvin.size(); ++probeIndex) {
        rampResolvedKelvin[probeIndex] =
            resolveAuthoritativeMoltenBulkTemperatureKelvin(rampProbeSkinsKelvin[probeIndex], highPressureSolidusKelvin,
                                                            highPressureLiquidusKelvin, 1'000.0, 0.86, 0.40);
    }
    const double expectedMidpointRampKelvin = 925.0 + 0.5 * (expectedHighPressureBulkKelvin - 925.0);
    const bool smoothShorelineRampPassed =
        std::abs(resolvedColdGraniteCapKelvin - 268.0) == 0.0 &&
        std::abs(resolvedSeed42CoolSkinKelvin - expectedHighPressureBulkKelvin) < 1.0e-12 &&
        rampResolvedKelvin[0U] == 799.0 && rampResolvedKelvin[0U] < rampResolvedKelvin[1U] &&
        rampResolvedKelvin[1U] < rampResolvedKelvin[2U] && rampResolvedKelvin[2U] < rampResolvedKelvin[3U] &&
        rampResolvedKelvin[3U] < rampResolvedKelvin[4U] &&
        std::abs(rampResolvedKelvin[2U] - expectedMidpointRampKelvin) < 1.0e-9 &&
        std::abs(rampResolvedKelvin[4U] - expectedHighPressureBulkKelvin) < 1.0e-12;

    // K2: Verify C^1 smoothness across liquidMassFraction = 0.40 (percolation threshold) and mobileDepthMeters = 0.02 m
    // both in resolveAuthoritativeMoltenBulkTemperatureKelvin and in evaluateMagmaOceanCrust (with and without nearby
    // molten fluid) — zero +460 K / +720 K discontinuous cliff while preserving exact 268 K granite == 0.0.
    const auto sampleCrustAtFractionAndDepth = [](double liquidFraction, double depthMeters,
                                                  bool hasNearbyFluid) noexcept {
        constexpr double probeSkinKelvin = 1'200.0;
        constexpr double probeSolidusKelvin = 1'400.0;
        constexpr double probeLiquidusKelvin = 2'050.0;
        constexpr double probePercolation = 0.40;
        const double bulkKelvin = resolveAuthoritativeMoltenBulkTemperatureKelvin(
            probeSkinKelvin, probeSolidusKelvin, probeLiquidusKelvin, depthMeters, liquidFraction, probePercolation);
        const MagmaOceanCrustSample sample = evaluateMagmaOceanCrust(
            MagmaOceanCrustQuery{
                .surfaceDirectionUnit = {1.0, 0.0, 0.0},
                .planetRadiusMeters = 6'371'000.0,
                .bulkTemperatureKelvin = bulkKelvin,
                .solidusTemperatureKelvin = probeSolidusKelvin,
                .liquidusTemperatureKelvin = probeLiquidusKelvin,
                .mobileDepthMeters = depthMeters,
                .liquidMassFraction = liquidFraction,
                .meltPercolationThreshold = probePercolation,
                .elapsedSeconds = 0.0,
                .filterWidthMeters = 0.25,
                .worldCrustSeed = 42U,
                .hasNearbyMoltenFluid = hasNearbyFluid,
            },
            {0.10f, 0.09f, 0.08f});
        return std::pair{bulkKelvin, static_cast<double>(sample.surfaceTemperatureKelvin)};
    };
    const auto [bulkMelt039, surfaceMelt039Dry] = sampleCrustAtFractionAndDepth(0.39, 1.0, false);
    const auto [bulkMelt040, surfaceMelt040Dry] = sampleCrustAtFractionAndDepth(0.40, 1.0, false);
    const auto [bulkMelt040Plus, surfaceMelt040PlusDry] = sampleCrustAtFractionAndDepth(0.4000001, 1.0, false);
    const auto [bulkMelt041, surfaceMelt041Dry] = sampleCrustAtFractionAndDepth(0.41, 1.0, false);
    const auto [bulkMelt045, surfaceMelt045Dry] = sampleCrustAtFractionAndDepth(0.45, 1.0, false);
    const auto [bulkMelt050, surfaceMelt050Dry] = sampleCrustAtFractionAndDepth(0.50, 1.0, false);
    const auto [bulkMelt040Near, surfaceMelt040Near] = sampleCrustAtFractionAndDepth(0.40, 1.0, true);
    const auto [bulkMelt040PlusNear, surfaceMelt040PlusNear] = sampleCrustAtFractionAndDepth(0.4000001, 1.0, true);
    const auto [bulkDepth0019, surfaceDepth0019] = sampleCrustAtFractionAndDepth(0.80, 0.019, true);
    const auto [bulkDepth0020, surfaceDepth0020] = sampleCrustAtFractionAndDepth(0.80, 0.020, true);
    const auto [bulkDepth0020Plus, surfaceDepth0020Plus] = sampleCrustAtFractionAndDepth(0.80, 0.0200001, true);
    const auto [bulkDepth0021, surfaceDepth0021] = sampleCrustAtFractionAndDepth(0.80, 0.021, true);
    const auto [bulkDepth020, surfaceDepth020] = sampleCrustAtFractionAndDepth(0.80, 0.20, true);
    const bool smoothMeltAndDepthThresholdsPassed =
        bulkMelt039 == 1'200.0 && bulkMelt040 == 1'200.0 && std::abs(bulkMelt040Plus - bulkMelt040) < 1.0e-3 &&
        std::abs(surfaceMelt040PlusDry - surfaceMelt040Dry) < 1.0e-2 &&
        std::abs(surfaceMelt040PlusNear - surfaceMelt040Near) < 1.0e-2 && bulkMelt040 < bulkMelt041 &&
        bulkMelt041 < bulkMelt045 && bulkMelt045 < bulkMelt050 && std::abs(bulkMelt050 - 1'725.0) < 1.0e-9 &&
        bulkDepth0019 == 1'200.0 && bulkDepth0020 == 1'200.0 && std::abs(bulkDepth0020Plus - bulkDepth0020) < 1.0e-3 &&
        std::abs(surfaceDepth0020Plus - surfaceDepth0020) < 1.0e-2 && bulkDepth0020 < bulkDepth0021 &&
        bulkDepth0021 < bulkDepth020 && std::abs(bulkDepth020 - 1'920.0) < 1.0e-9 && bulkMelt040Near == 1'200.0 &&
        std::abs(bulkMelt040PlusNear - 1'200.0) < 1.0e-3 && std::isfinite(surfaceMelt039Dry) &&
        std::isfinite(surfaceMelt041Dry) && std::isfinite(surfaceMelt045Dry) && std::isfinite(surfaceMelt050Dry) &&
        std::isfinite(surfaceDepth0019) && std::isfinite(surfaceDepth0021) && std::isfinite(surfaceDepth020);

    // 2. End-to-end SurfaceRelief sampling outside the 128 m localFlow disc on the real Step-0 magma ocean.
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{1.0, 0.0, 0.0};
    PersistentSurfaceFlowStore store{};
    auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, world, siteDirection, 0.0, false, &workQueue);
    if (!tile || !(*tile)->snapshot) {
        return false;
    }
    auto relief = prepareSurfaceRelief(world);
    if (!relief) {
        return false;
    }
    relief = attachLocalSurfaceFlowSnapshot(relief, (*tile)->snapshot);

    const glm::dvec3 tangentEast{0.0, 0.0, -1.0};
    const glm::dvec3 tangentNorth{0.0, 1.0, 0.0};
    const glm::dvec3 outsideDiscCenter = glm::normalize(siteDirection + tangentEast * (400.0 / radiusMeters));
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const regionalCrustCascade::RegionalCascadeSamplingOptions photometricOptions{
        .allowNonBlockingVisualFallback = true,
    };
    const SurfaceMaterialSample outsidePhotometric =
        sampleSurfaceReliefWithHint(*relief, outsideDiscCenter, hint, nullptr, &photometricOptions);

    float maximumOutsideCrustTemperatureKelvin = 0.0f;
    float minimumOutsideCrustTemperatureKelvin = 1.0e9f;
    for (int sampleIndex = 0; sampleIndex < 64; ++sampleIndex) {
        const double offsetEast = static_cast<double>(sampleIndex % 8) * 1.1;
        const double offsetNorth = static_cast<double>(sampleIndex / 8) * 1.1;
        const glm::dvec3 probeDirection = glm::normalize(outsideDiscCenter + tangentEast * (offsetEast / radiusMeters) +
                                                         tangentNorth * (offsetNorth / radiusMeters));
        const SurfaceMaterialSample probeSample = sampleSurfaceReliefWithHint(*relief, probeDirection, hint);
        maximumOutsideCrustTemperatureKelvin =
            std::max(maximumOutsideCrustTemperatureKelvin, probeSample.surfaceTemperatureKelvin);
        minimumOutsideCrustTemperatureKelvin =
            std::min(minimumOutsideCrustTemperatureKelvin, probeSample.surfaceTemperatureKelvin);
    }

    const bool stepZeroUnitPassed = resolvedMoltenBulkKelvin > 2'050.0 &&
                                    stepZeroPhotometricSample.crustActivityWeight > 0.99f &&
                                    stepZeroPhotometricSample.surfaceTemperatureKelvin > 1'400.0f;
    const bool outsideDiscContinuityPassed =
        outsidePhotometric.surfaceTemperatureKelvin > 1'400.0f && maximumOutsideCrustTemperatureKelvin > 1'600.0f &&
        minimumOutsideCrustTemperatureKelvin > 500.0f &&
        maximumOutsideCrustTemperatureKelvin > minimumOutsideCrustTemperatureKelvin + 400.0f;

    std::printf("  [4G-6j-b step0-magma] resolvedBulk=%.1fK coolSkin1200=%.1fK ramp=[%.1f,%.1f,%.1f,%.1f,%.1f]K "
                "photoCrust=%.1fK(w=%.3f) outsideDiscPhoto=%.1fK outsideRange=[%.1f, %.1f]K coldZero=%d k2Smooth=%d\n",
                resolvedMoltenBulkKelvin, resolvedSeed42CoolSkinKelvin, rampResolvedKelvin[0U], rampResolvedKelvin[1U],
                rampResolvedKelvin[2U], rampResolvedKelvin[3U], rampResolvedKelvin[4U],
                static_cast<double>(stepZeroPhotometricSample.surfaceTemperatureKelvin),
                static_cast<double>(stepZeroPhotometricSample.crustActivityWeight),
                static_cast<double>(outsidePhotometric.surfaceTemperatureKelvin),
                static_cast<double>(minimumOutsideCrustTemperatureKelvin),
                static_cast<double>(maximumOutsideCrustTemperatureKelvin), coldUnmodified ? 1 : 0,
                smoothMeltAndDepthThresholdsPassed ? 1 : 0);
    return stepZeroUnitPassed && coldUnmodified && smoothShorelineRampPassed && smoothMeltAndDepthThresholdsPassed &&
           outsideDiscContinuityPassed;
}

} // namespace derivean::engine::test
