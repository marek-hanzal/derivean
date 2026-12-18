// Cohesive engine tests (~355 lines) for Phase 4G-6j-b surface-flow paged seam flux history (255/256/257/1,024
// substeps), Phase 4G-6p smooth cubic Hermite magma shoreline ramp, and Step-0 horizon magma-ocean continuity outside
// the localFlow disc.
#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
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
        explicitZeroLookup.status == SeamFluxLookupStatus::ExplicitZeroFlux && explicitZeroLookup.record != nullptr &&
        availableLookup.status == SeamFluxLookupStatus::AvailableFlux && availableLookup.record != nullptr &&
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

    for (const std::uint64_t checkpoint : {255ULL, 256ULL, 257ULL, totalSubsteps}) {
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

    // Past history remains readable via lowerBoundByKey across all pages after catch-up.
    bool pastHistoryReadable = channel.size() == totalSubsteps && channel.pageCount() >= 8U;
    for (const std::uint64_t historicalSubstep : {1ULL, 255ULL, 256ULL, 257ULL, totalSubsteps}) {
        const std::size_t locatedIndex =
            channel.lowerBoundByKey(historicalSubstep, [](const SurfaceFlowSeamFluxRecord& candidate) noexcept {
                return candidate.canonicalSubstepIndex;
            });
        pastHistoryReadable &=
            locatedIndex < channel.size() && channel[locatedIndex].canonicalSubstepIndex == historicalSubstep;
    }

    std::printf("  [4G-6j-b seam-1024] records=%zu pages=%zu dupOk=%d conflictRej=%d lookupOk=%d checkpointsOk=%d "
                "zeroDebt=%d pastReadable=%d\n",
                channel.size(), channel.pageCount(), idempotentDuplicateAccepted ? 1 : 0,
                conflictingDuplicateRejected ? 1 : 0, lookupSemanticsPassed ? 1 : 0, checkpointsConserved ? 1 : 0,
                zeroRemainingDebt ? 1 : 0, pastHistoryReadable ? 1 : 0);
    return idempotentDuplicateAccepted && conflictingDuplicateRejected && lookupSemanticsPassed &&
           checkpointsConserved && zeroRemainingDebt && pastHistoryReadable;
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
                "photoCrust=%.1fK(w=%.3f) outsideDiscPhoto=%.1fK outsideRange=[%.1f, %.1f]K coldZero=%d\n",
                resolvedMoltenBulkKelvin, resolvedSeed42CoolSkinKelvin, rampResolvedKelvin[0U], rampResolvedKelvin[1U],
                rampResolvedKelvin[2U], rampResolvedKelvin[3U], rampResolvedKelvin[4U],
                static_cast<double>(stepZeroPhotometricSample.surfaceTemperatureKelvin),
                static_cast<double>(stepZeroPhotometricSample.crustActivityWeight),
                static_cast<double>(outsidePhotometric.surfaceTemperatureKelvin),
                static_cast<double>(minimumOutsideCrustTemperatureKelvin),
                static_cast<double>(maximumOutsideCrustTemperatureKelvin), coldUnmodified ? 1 : 0);
    return stepZeroUnitPassed && coldUnmodified && smoothShorelineRampPassed && outsideDiscContinuityPassed;
}

} // namespace derivean::engine::test
