// Cohesive GPU and ledger contract tests for #137 (bounded run-length replay event ledger, complete resident memory accounting, 24h 5.184M-tick & variable-delta bounds, prefix-pruning clock invariance, cancellation rollback, and bit-exact Path A / Path B / #113 GPU replay) (720 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "replay/fn/MeasureResidentReplayMemory.hpp"
#include "replay/fn/CommitSurfaceReplayFrame.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

bool executeEngineLiveTick(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double requestedDeltaSeconds
) {
    const double consumedDeltaSeconds =
        engine::world::consumeFrameSimulationDeltaSeconds(worldState, requestedDeltaSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    simulationEngine.dispatchFrameSimulation(
        commandBuffer,
        worldState,
        consumedDeltaSeconds,
        glm::vec3{0.0f, 5.0f, 0.0f},
        glm::vec3{0.0f, -1.0f, 0.0f},
        false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return false;
    }
    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool executeEngineRadiativeJump(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpDeltaSeconds);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
        return false;
    }
    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool settleEngineReplayToCompletion(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int maximumFrames
) {
    for (int frameIndex = 0; frameIndex < maximumFrames && simulationEngine.isSurfaceTransitionInProgress(); ++frameIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            0.0,
            glm::vec3{0.0f, 5.0f, 0.0f},
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
            return false;
        }
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        simulationEngine.pollCompletedReadbacks(worldState, true);
    }
    if (simulationEngine.isSurfaceTransitionInProgress()) {
        simulationEngine.preparePendingSurfaceTransition(worldState);
    }
    return !simulationEngine.isSurfaceTransitionInProgress();
}

} // namespace

bool verifyBoundedReplayLedger137(const render::device::GraphicsDevice& graphicsDevice) {
    // Part A (#137): 24-hour (5,184,000 live 60 Hz ticks) constant-delta session at both t = 0 and
    // t = 4.5 Gyr collapses into 1 run (<= 256 B), preserves bit-invariant split clocks across prefix
    // pruning, and rolls back cleanly while preserving subsequent coalescing.
    {
        constexpr std::uint64_t kTwentyFourHoursSixtyHertzTicks = 5'184'000ULL;
        constexpr double kCanonicalStepDeltaSeconds = 1.0 / 60.0;
        const std::array<double, 2> epochOriginsSeconds{0.0, 1.42e17};

        for (double epochOriginSeconds : epochOriginsSeconds) {
            engine::world::SimulationWorldState ledgerWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::setWorldSimulationClock(
                ledgerWorld,
                derivean::simulation::time::makeSimulationClock(epochOriginSeconds, 0.0)
            );
            render::simulation::SurfaceRegionPersistenceState persistence{};
            render::simulation::resetSurfaceRegionPersistence(persistence, ledgerWorld, true);

            for (std::uint64_t tickIndex = 0ULL; tickIndex < kTwentyFourHoursSixtyHertzTicks; ++tickIndex) {
                engine::world::advanceWorldSimulationClock(ledgerWorld, kCanonicalStepDeltaSeconds);
                const auto currentClock = engine::world::resolveWorldSimulationClock(ledgerWorld);
                const auto stepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
                    derivean::simulation::time::advanceSimulationClock(currentClock, -kCanonicalStepDeltaSeconds)
                );
                render::simulation::appendCommittedSimulationEvent(
                    persistence.committedSimulationEvents,
                    render::simulation::CommittedSimulationEvent{
                        derivean::simulation::time::toTotalSeconds(stepStartClock),
                        kCanonicalStepDeltaSeconds,
                        false,
                        stepStartClock,
                    }
                );
            }

            const render::simulation::ResidentReplayMemoryAccounting accounting =
                render::simulation::computeResidentReplayMemoryAccounting(persistence);
            if (accounting.committedEventLogicalCount != kTwentyFourHoursSixtyHertzTicks ||
                accounting.committedEventRunCount != 1U ||
                accounting.committedEventLedgerBytes > 256U ||
                accounting.totalReplayMetadataBytes >= 32U * 1024U ||
                accounting.totalResidentReplayBytes !=
                    accounting.totalReplayMetadataBytes +
                        accounting.surfaceRegionCacheSnapshotBytes +
                        accounting.persistentModifiedSiteHotSnapshotBytes) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#137 Part A 24h accounting @ %.2e s): events=%llu runs=%zu ledgerBytes=%zu metadataBytes=%zu\n",
                    epochOriginSeconds,
                    static_cast<unsigned long long>(accounting.committedEventLogicalCount),
                    accounting.committedEventRunCount,
                    accounting.committedEventLedgerBytes,
                    accounting.totalReplayMetadataBytes
                );
                return false;
            }

            // Capture exact clocks before prefix pruning, prune the first 5,180,000 events, and confirm
            // surviving events retain bit-identical split-clock representation.
            constexpr std::uint64_t kPruneBoundaryIndex = 5'180'000ULL;
            const std::array<std::uint64_t, 5> probeIndices{
                kPruneBoundaryIndex,
                kPruneBoundaryIndex + 1ULL,
                kPruneBoundaryIndex + 1999ULL,
                kTwentyFourHoursSixtyHertzTicks - 2ULL,
                kTwentyFourHoursSixtyHertzTicks - 1ULL,
            };
            std::array<render::simulation::CommittedSimulationEvent, 5> eventsBeforePrune{};
            for (std::size_t probeOffset = 0U; probeOffset < probeIndices.size(); ++probeOffset) {
                if (!render::simulation::readCommittedSimulationEventAt(
                        persistence.committedSimulationEvents,
                        probeIndices[probeOffset],
                        eventsBeforePrune[probeOffset]
                    )) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#137 Part A pre-prune readback)\n");
                    return false;
                }
                const double expectedOffsetSeconds =
                    static_cast<double>(probeIndices[probeOffset]) * kCanonicalStepDeltaSeconds;
                const double actualOffsetSeconds =
                    derivean::simulation::time::computeSimulationClockDifferenceSeconds(
                        eventsBeforePrune[probeOffset].startElapsedClock,
                        derivean::simulation::time::makeSimulationClock(epochOriginSeconds, 0.0)
                    );
                if (std::abs(actualOffsetSeconds - expectedOffsetSeconds) > 1.0e-9 ||
                    eventsBeforePrune[probeOffset].deltaSeconds != kCanonicalStepDeltaSeconds ||
                    eventsBeforePrune[probeOffset].isRadiativeCoolingEvent) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#137 Part A clock precision @ %.2e s): expected=%.12f actual=%.12f\n",
                        epochOriginSeconds,
                        expectedOffsetSeconds,
                        actualOffsetSeconds
                    );
                    return false;
                }
            }

            // Verify rollback truncation & resumed coalescing into the exact same single run.
            const auto savedTailClock =
                persistence.committedSimulationEvents.eventRuns.back().latestRecordedStartClock;
            engine::world::advanceWorldSimulationClock(ledgerWorld, kCanonicalStepDeltaSeconds);
            const auto extraStepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
                derivean::simulation::time::advanceSimulationClock(
                    engine::world::resolveWorldSimulationClock(ledgerWorld),
                    -kCanonicalStepDeltaSeconds
                )
            );
            render::simulation::appendCommittedSimulationEvent(
                persistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{
                    derivean::simulation::time::toTotalSeconds(extraStepStartClock),
                    kCanonicalStepDeltaSeconds,
                    false,
                    extraStepStartClock,
                }
            );
            render::simulation::truncateCommittedSimulationEventLedger(
                persistence.committedSimulationEvents,
                kTwentyFourHoursSixtyHertzTicks,
                true,
                savedTailClock
            );
            render::simulation::appendCommittedSimulationEvent(
                persistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{
                    derivean::simulation::time::toTotalSeconds(extraStepStartClock),
                    kCanonicalStepDeltaSeconds,
                    false,
                    extraStepStartClock,
                }
            );
            if (persistence.committedSimulationEvents.eventRuns.size() != 1U ||
                render::simulation::computeCommittedSimulationEventCount(persistence.committedSimulationEvents) !=
                    kTwentyFourHoursSixtyHertzTicks + 1ULL) {
                std::fprintf(stderr, "[test-gpu] FAILED (#137 Part A rollback & resumed coalescing)\n");
                return false;
            }
            render::simulation::truncateCommittedSimulationEventLedger(
                persistence.committedSimulationEvents,
                kTwentyFourHoursSixtyHertzTicks,
                true,
                savedTailClock
            );

            render::simulation::pruneCommittedSimulationEventLedgerPrefix(
                persistence.committedSimulationEvents,
                kPruneBoundaryIndex
            );
            render::simulation::CommittedSimulationEvent prunedProbeEvent{};
            if (render::simulation::readCommittedSimulationEventAt(
                    persistence.committedSimulationEvents,
                    kPruneBoundaryIndex - 1ULL,
                    prunedProbeEvent
                )) {
                std::fprintf(stderr, "[test-gpu] FAILED (#137 Part A pruned event still readable)\n");
                return false;
            }
            for (std::size_t probeOffset = 0U; probeOffset < probeIndices.size(); ++probeOffset) {
                render::simulation::CommittedSimulationEvent eventAfterPrune{};
                if (!render::simulation::readCommittedSimulationEventAt(
                        persistence.committedSimulationEvents,
                        probeIndices[probeOffset],
                        eventAfterPrune
                    ) ||
                    eventAfterPrune.startElapsedClock.epochSeconds !=
                        eventsBeforePrune[probeOffset].startElapsedClock.epochSeconds ||
                    eventAfterPrune.startElapsedClock.localSeconds !=
                        eventsBeforePrune[probeOffset].startElapsedClock.localSeconds ||
                    eventAfterPrune.startElapsedSeconds != eventsBeforePrune[probeOffset].startElapsedSeconds) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#137 Part A post-prune clock bit-exactness)\n");
                    return false;
                }
            }
        }
    }

    // Part B (#137): Variable-delta alternating ticks (200,000 ticks with old region pinned at event 0)
    // stay strictly bounded under the hard run cap while conserving total event count, total duration,
    // CFL-safe deltas, and exact untouched recent tail; PLUS #113 persistent-site orbital warp archiving
    // of a 5,184,000-tick ledger stays O(1) runs and bytes.
    {
        constexpr std::uint64_t kAlternatingTickCount = 200'000ULL;
        const std::array<double, 4> alternatingDeltasSeconds{0.015, 0.017, 0.016, 0.018};
        engine::world::SimulationWorldState variableWorld = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::SurfaceRegionPersistenceState variablePersistence{};
        render::simulation::resetSurfaceRegionPersistence(variablePersistence, variableWorld, true);

        double expectedTotalElapsedSeconds = 0.0;
        std::size_t peakRunCount = 0U;
        std::size_t peakLedgerBytes = 0U;
        for (std::uint64_t tickIndex = 0ULL; tickIndex < kAlternatingTickCount; ++tickIndex) {
            const double stepDeltaSeconds = alternatingDeltasSeconds[static_cast<std::size_t>(tickIndex % 4ULL)];
            expectedTotalElapsedSeconds += stepDeltaSeconds;
            engine::world::advanceWorldSimulationClock(variableWorld, stepDeltaSeconds);
            const auto stepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
                derivean::simulation::time::advanceSimulationClock(
                    engine::world::resolveWorldSimulationClock(variableWorld),
                    -stepDeltaSeconds
                )
            );
            render::simulation::appendCommittedSimulationEvent(
                variablePersistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{
                    derivean::simulation::time::toTotalSeconds(stepStartClock),
                    stepDeltaSeconds,
                    false,
                    stepStartClock,
                }
            );
            if (variablePersistence.committedSimulationEvents.eventRuns.size() >
                variablePersistence.committedSimulationEvents.maximumRetainedEventRuns) {
                render::simulation::compactCommittedSimulationEventLedger(variablePersistence);
            }
            peakRunCount = std::max(peakRunCount, variablePersistence.committedSimulationEvents.eventRuns.size());
            peakLedgerBytes = std::max(
                peakLedgerBytes,
                render::simulation::computeCommittedSimulationEventLedgerBytes(
                    variablePersistence.committedSimulationEvents
                )
            );
        }
        render::simulation::compactCommittedSimulationEventLedger(variablePersistence);

        const render::simulation::ResidentReplayMemoryAccounting variableAccounting =
            render::simulation::computeResidentReplayMemoryAccounting(variablePersistence);
        const double retainedTotalElapsedSeconds =
            render::simulation::accumulateLiveElapsedSecondsInCommittedLedgerRange(
                variablePersistence.committedSimulationEvents,
                0ULL,
                kAlternatingTickCount
            );
        bool allRunsWithinCourantRange = true;
        for (const auto& eventRun : variablePersistence.committedSimulationEvents.eventRuns) {
            if (eventRun.deltaSeconds < 0.015 - 1.0e-12 || eventRun.deltaSeconds > 0.018 + 1.0e-12) {
                allRunsWithinCourantRange = false;
                break;
            }
        }
        bool recentTailExact = true;
        for (std::uint64_t tailOffset = 0ULL; tailOffset < 1024ULL; ++tailOffset) {
            const std::uint64_t logicalIndex = kAlternatingTickCount - 1024ULL + tailOffset;
            render::simulation::CommittedSimulationEvent tailEvent{};
            if (!render::simulation::readCommittedSimulationEventAt(
                    variablePersistence.committedSimulationEvents,
                    logicalIndex,
                    tailEvent
                ) ||
                tailEvent.deltaSeconds != alternatingDeltasSeconds[static_cast<std::size_t>(logicalIndex % 4ULL)]) {
                recentTailExact = false;
                break;
            }
        }
        if (variableAccounting.committedEventLogicalCount != kAlternatingTickCount ||
            peakRunCount > render::simulation::CommittedSimulationEventLedger::kDefaultMaximumRetainedEventRuns ||
            variableAccounting.committedEventLedgerBytes > 768U * 1024U ||
            variableAccounting.totalReplayMetadataBytes >= 1024U * 1024U ||
            std::abs(retainedTotalElapsedSeconds - expectedTotalElapsedSeconds) > 1.0e-6 ||
            !allRunsWithinCourantRange ||
            !recentTailExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#137 Part B variable-delta bound): events=%llu peakRuns=%zu peakBytes=%zu metadataBytes=%zu elapsedDiff=%.3e courant=%d recentTail=%d\n",
                static_cast<unsigned long long>(variableAccounting.committedEventLogicalCount),
                peakRunCount,
                peakLedgerBytes,
                variableAccounting.totalReplayMetadataBytes,
                std::abs(retainedTotalElapsedSeconds - expectedTotalElapsedSeconds),
                allRunsWithinCourantRange ? 1 : 0,
                recentTailExact ? 1 : 0
            );
            return false;
        }

        // Part B2: Persistent modified site orbital macro-warp archiving of 5,184,000 constant ticks
        // + 1,000 radiative warp quanta remains O(1) runs and bytes.
        render::simulation::SurfaceRegionPersistenceState archivePersistence{};
        render::simulation::appendCommittedSimulationEventRun(
            archivePersistence.committedSimulationEvents,
            render::simulation::CommittedSimulationEvent{0.0, 1.0 / 60.0, false},
            5'184'000ULL
        );
        render::simulation::PersistentModifiedSurfaceSite archivedSite{};
        archivedSite.creationEventIndex = 100'000ULL;
        archivePersistence.persistentModifiedSites.push_back(archivedSite);
        for (int warpStepIndex = 0; warpStepIndex < 1000; ++warpStepIndex) {
            render::simulation::recordOrbitalMacroWarpStepForPersistentSites(
                archivePersistence,
                derivean::simulation::time::makeSimulationClock(86400.0 + static_cast<double>(warpStepIndex) * 86400.0),
                86400.0
            );
        }
        const auto archiveStart = std::chrono::steady_clock::now();
        render::simulation::archiveCommittedEventsAndOrbitalWarpForPersistentSites(archivePersistence);
        const double archiveMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - archiveStart).count();
        const auto& archivedSiteAfterWarp = archivePersistence.persistentModifiedSites.front();
        const auto archiveAccounting = render::simulation::computeResidentReplayMemoryAccounting(archivePersistence);
        const double archivedLiveSeconds =
            render::simulation::accumulateLiveElapsedSecondsInCommittedLedgerRange(
                archivedSiteAfterWarp.archivedPreWarpEvents,
                0ULL,
                render::simulation::computeCommittedSimulationEventCount(archivedSiteAfterWarp.archivedPreWarpEvents)
            );
        if (render::simulation::computeCommittedSimulationEventCount(archivedSiteAfterWarp.archivedPreWarpEvents) !=
                5'085'000ULL ||
            archivedSiteAfterWarp.archivedPreWarpEvents.eventRuns.size() != 2U ||
            archiveAccounting.persistentModifiedSiteMetadataBytes > 16U * 1024U ||
            std::abs(archivedLiveSeconds - (5'084'000.0 / 60.0)) > 1.0e-6 ||
            archiveMilliseconds > 5.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#137 Part B2 site warp archive): events=%llu runs=%zu siteMetaBytes=%zu liveSec=%.3f ms=%.3f\n",
                static_cast<unsigned long long>(
                    render::simulation::computeCommittedSimulationEventCount(archivedSiteAfterWarp.archivedPreWarpEvents)
                ),
                archivedSiteAfterWarp.archivedPreWarpEvents.eventRuns.size(),
                archiveAccounting.persistentModifiedSiteMetadataBytes,
                archivedLiveSeconds,
                archiveMilliseconds
            );
            return false;
        }
        std::printf(
            "[test-gpu] #137 bounded ledger bounds: 24h60Hz=(5184000 ev, 1 run, <=256 B) | variable200k=(peakRuns=%zu/4096, ledger=%zu B, meta=%zu B) | siteArchive5.08M=(2 runs, %.3f ms)\n",
            peakRunCount,
            variableAccounting.committedEventLedgerBytes,
            variableAccounting.totalReplayMetadataBytes,
            archiveMilliseconds
        );
    }

    // Part C (#137): End-to-end Metal GPU verification covering cancellation rollback, Path A cache hit,
    // Path B cache eviction (interleaved live + radiative + live runs AND variable-delta runs), complete
    // resident memory accounting (metadata + hot cache slots), and #113 same-physical-place edit parity.
    {
        engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
        referenceWorld.isSimulationPaused = false;
        detourWorld.isSimulationPaused = false;
        engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine referenceEngine;
        render::simulation::GpuSimulationEngine detourEngine;
        if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
            !detourEngine.initialize(graphicsDevice, detourWorld)) {
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        detourEngine.setReplayStepBudgetPerFrame(5U);

        const auto homeDirection = referenceWorld.surfaceAnchor.anchorDirection;
        const std::uint32_t moltenSlot = derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::makeMoltenMaterial(
                derivean::simulation::material::MaterialIdentifier::Peridotite
            )
        );
        engine::voxel::SurfaceLocalModification homeModification{};
        homeModification.centerUnitDirection = homeDirection;
        homeModification.radiusMeters = 10.0;
        homeModification.bedrockElevationDeltaMeters = 16.0f;
        homeModification.overrideTemperatureKelvin = 1920.0f;
        homeModification.overrideGpuMaterialIndex = static_cast<float>(moltenSlot);
        if (!referenceEngine.applyLocalSurfaceModification(referenceWorld, homeModification) ||
            !detourEngine.applyLocalSurfaceModification(detourWorld, homeModification)) {
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        // Run 20 live 60 Hz ticks on both engines, then verify cancelled command-buffer rollback on detourEngine.
        for (int tickIndex = 0; tickIndex < 20; ++tickIndex) {
            if (!executeEngineLiveTick(graphicsDevice, referenceEngine, referenceWorld, 1.0 / 60.0) ||
                !executeEngineLiveTick(graphicsDevice, detourEngine, detourWorld, 1.0 / 60.0)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }
        {
            SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            detourEngine.beginFrameSubmission(cancelledCommandBuffer, detourWorld);
            for (int cancelledTick = 0; cancelledTick < 2; ++cancelledTick) {
                const double cancelledDelta =
                    engine::world::consumeFrameSimulationDeltaSeconds(detourWorld, 1.0 / 60.0);
                detourEngine.dispatchFrameSimulation(
                    cancelledCommandBuffer,
                    detourWorld,
                    cancelledDelta,
                    glm::vec3{0.0f, 5.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
            detourEngine.trackSubmittedFence(nullptr, false, &detourWorld);
        }
        for (int tickIndex = 0; tickIndex < 10; ++tickIndex) {
            if (!executeEngineLiveTick(graphicsDevice, referenceEngine, referenceWorld, 1.0 / 60.0) ||
                !executeEngineLiveTick(graphicsDevice, detourEngine, detourWorld, 1.0 / 60.0)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }
        const auto postRollbackAccounting = detourEngine.residentReplayMemoryAccounting();
        if (postRollbackAccounting.committedEventLogicalCount != 30ULL ||
            postRollbackAccounting.committedEventRunCount != 1U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#137 Part C cancellation rollback): events=%llu runs=%zu\n",
                static_cast<unsigned long long>(postRollbackAccounting.committedEventLogicalCount),
                postRollbackAccounting.committedEventRunCount
            );
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        // Path A (hot cache hit): detour to antipode, run 30 live 60 Hz ticks, return and verify bit-exact parity.
        const auto antipodeDirection = derivean::simulation::math::scaleVector(homeDirection, -1.0);
        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, antipodeDirection);
        detourEngine.preparePendingSurfaceTransition(detourWorld);
        for (int tickIndex = 0; tickIndex < 30; ++tickIndex) {
            if (!executeEngineLiveTick(graphicsDevice, referenceEngine, referenceWorld, 1.0 / 60.0) ||
                !executeEngineLiveTick(graphicsDevice, detourEngine, detourWorld, 1.0 / 60.0)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }
        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, homeDirection);
        detourEngine.preparePendingSurfaceTransition(detourWorld);
        if (!settleEngineReplayToCompletion(graphicsDevice, detourEngine, detourWorld, 80)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#137 Part C Path A replay did not settle)\n");
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> referenceStates;
        std::vector<engine::gpu::GpuSurfaceCellState> detourStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> referenceLedger{};
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> detourLedger{};
        if (!referenceEngine.downloadActiveSurfaceStates(referenceStates) ||
            !detourEngine.downloadActiveSurfaceStates(detourStates) ||
            !referenceEngine.downloadSurfaceBoundaryLedger(referenceLedger) ||
            !detourEngine.downloadSurfaceBoundaryLedger(detourLedger)) {
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        const bool pathABitExact =
            (referenceStates.size() == detourStates.size()) &&
            (std::memcmp(
                 referenceStates.data(),
                 detourStates.data(),
                 referenceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
             ) == 0) &&
            (std::memcmp(referenceLedger.data(), detourLedger.data(), sizeof(referenceLedger)) == 0);
        const auto pathAAccounting = detourEngine.residentReplayMemoryAccounting();
        if (!pathABitExact ||
            pathAAccounting.committedEventRunCount != 1U ||
            pathAAccounting.committedEventLogicalCount != 60ULL ||
            pathAAccounting.surfaceRegionCacheSnapshotBytes < 64U * 1024U * 1024U ||
            pathAAccounting.totalReplayMetadataBytes >= 256U * 1024U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#137 Part C Path A): bitExact=%d runs=%zu events=%llu cacheBytes=%zu metaBytes=%zu\n",
                pathABitExact ? 1 : 0,
                pathAAccounting.committedEventRunCount,
                static_cast<unsigned long long>(pathAAccounting.committedEventLogicalCount),
                pathAAccounting.surfaceRegionCacheSnapshotBytes,
                pathAAccounting.totalReplayMetadataBytes
            );
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        // Path B (evicted from four-slot LRU cache): visit 5 distant sites, run 20 live ticks +
        // +3600 s radiative jump + 16 alternating variable-delta ticks, return to evicted home and verify
        // 100% bit-exact GPU cells, boundary ledger, and #113 local modification parity.
        for (int evictionIndex = 0; evictionIndex < 5; ++evictionIndex) {
            const auto evictionDirection = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(
                -45.0 + 18.0 * static_cast<double>(evictionIndex),
                70.0 + 50.0 * static_cast<double>(evictionIndex)
            );
            engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(detourWorld, evictionDirection);
            detourEngine.preparePendingSurfaceTransition(detourWorld);
            if (!settleEngineReplayToCompletion(graphicsDevice, detourEngine, detourWorld, 40)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }
        for (int tickIndex = 0; tickIndex < 20; ++tickIndex) {
            if (!executeEngineLiveTick(graphicsDevice, referenceEngine, referenceWorld, 1.0 / 60.0) ||
                !executeEngineLiveTick(graphicsDevice, detourEngine, detourWorld, 1.0 / 60.0)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }
        if (!executeEngineRadiativeJump(graphicsDevice, referenceEngine, referenceWorld, 3600.0) ||
            !executeEngineRadiativeJump(graphicsDevice, detourEngine, detourWorld, 3600.0)) {
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        const std::array<double, 2> variableStepPairSeconds{0.015, 0.017};
        for (int tickIndex = 0; tickIndex < 16; ++tickIndex) {
            const double stepDeltaSeconds = variableStepPairSeconds[static_cast<std::size_t>(tickIndex % 2)];
            if (!executeEngineLiveTick(graphicsDevice, referenceEngine, referenceWorld, stepDeltaSeconds) ||
                !executeEngineLiveTick(graphicsDevice, detourEngine, detourWorld, stepDeltaSeconds)) {
                referenceEngine.shutdown();
                detourEngine.shutdown();
                return false;
            }
        }

        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, homeDirection);
        detourEngine.preparePendingSurfaceTransition(detourWorld);
        if (!settleEngineReplayToCompletion(graphicsDevice, detourEngine, detourWorld, 200)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#137 Part C Path B replay did not settle)\n");
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        if (!referenceEngine.downloadActiveSurfaceStates(referenceStates) ||
            !detourEngine.downloadActiveSurfaceStates(detourStates) ||
            !referenceEngine.downloadSurfaceBoundaryLedger(referenceLedger) ||
            !detourEngine.downloadSurfaceBoundaryLedger(detourLedger)) {
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }
        const bool geothermalExchangeWasRecorded = std::any_of(
            referenceStates.begin(), referenceStates.end(),
            [](const auto& cell) { return readSurfaceGeothermalDepthEnthalpy(cell) != 0.0; }
        );
        const bool pathBBitExact =
            (referenceStates.size() == detourStates.size()) &&
            (std::memcmp(
                 referenceStates.data(),
                 detourStates.data(),
                 referenceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
             ) == 0) &&
            (std::memcmp(referenceLedger.data(), detourLedger.data(), sizeof(referenceLedger)) == 0);
        const auto pathBAccounting = detourEngine.residentReplayMemoryAccounting();

        referenceEngine.shutdown();
        detourEngine.shutdown();

        if (!geothermalExchangeWasRecorded || !pathBBitExact ||
            pathBAccounting.committedEventLogicalCount != 97ULL ||
            pathBAccounting.committedEventRunCount != 18U ||
            pathBAccounting.totalReplayMetadataBytes >= 256U * 1024U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#137/#191 Part C Path B): geothermalExchange=%d bitExact=%d events=%llu runs=%zu metaBytes=%zu totalResident=%zu\n",
                geothermalExchangeWasRecorded ? 1 : 0,
                pathBBitExact ? 1 : 0,
                static_cast<unsigned long long>(pathBAccounting.committedEventLogicalCount),
                pathBAccounting.committedEventRunCount,
                pathBAccounting.totalReplayMetadataBytes,
                pathBAccounting.totalResidentReplayBytes
            );
            return false;
        }
        std::printf(
            "[test-gpu] #137 GPU end-to-end: rollback=1 | PathA(bitExact=1, runs=%zu, cache=%zu MiB, meta=%zu B) | PathB+radiative+varDelta+#113(bitExact=1, events=%llu, runs=%zu, meta=%zu B, resident=%zu MiB)\n",
            pathAAccounting.committedEventRunCount,
            pathAAccounting.surfaceRegionCacheSnapshotBytes / (1024U * 1024U),
            pathAAccounting.totalReplayMetadataBytes,
            static_cast<unsigned long long>(pathBAccounting.committedEventLogicalCount),
            pathBAccounting.committedEventRunCount,
            pathBAccounting.totalReplayMetadataBytes,
            pathBAccounting.totalResidentReplayBytes / (1024U * 1024U)
        );
    }

    return true;
}

} // namespace derivean::application::test
