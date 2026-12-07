// Cohesive RAII facade coordinating GPU planet/surface steps, atomic reset uploads and rollback, split-clock canonical macro-step jumps and frame-budgeted orbital time-warp, 4-slot probe ring, D3-gated epoch-synced readbacks, and completion-gated fence retirement (1722 lines).
#include "simulation/service/GpuSimulationEngine.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/PlanetMantleDiffusionDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceLocalModificationPersistence.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <utility>

namespace derivean::render::simulation {

namespace {

std::uint64_t currentSteadyClockNanosecondsNow() noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
}

void retireCompletedSubmissionFences(
    GpuSimulationResources& resources,
    bool waitForAll
) noexcept {
    if (resources.gpuDevice == nullptr || resources.pendingRetiredSubmissionFences.empty()) {
        return;
    }
    auto& pendingFences = resources.pendingRetiredSubmissionFences;
    if (waitForAll) {
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            pendingFences.data(),
            static_cast<std::uint32_t>(pendingFences.size())
        );
        for (SDL_GPUFence* completedFence : pendingFences) {
            if (completedFence != nullptr) {
                SDL_ReleaseGPUFence(resources.gpuDevice, completedFence);
            }
        }
        pendingFences.clear();
        return;
    }

    constexpr std::size_t kCompletedBatchCapacity = 32U;
    std::array<SDL_GPUFence*, kCompletedBatchCapacity> completedBatch{};
    std::size_t completedBatchCount = 0U;
    auto flushCompletedBatch = [&]() noexcept {
        if (completedBatchCount == 0U) {
            return;
        }
        // Wait on already-signaled fences (zero GPU stall) so SDL3 D3D12 purges completed
        // command buffers from submittedCommandBuffers before returning fences to availableFences (#107).
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            completedBatch.data(),
            static_cast<std::uint32_t>(completedBatchCount)
        );
        for (std::size_t batchIndex = 0U; batchIndex < completedBatchCount; ++batchIndex) {
            SDL_ReleaseGPUFence(resources.gpuDevice, completedBatch[batchIndex]);
        }
        completedBatchCount = 0U;
    };

    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < pendingFences.size(); ++readIndex) {
        SDL_GPUFence* candidateFence = pendingFences[readIndex];
        if (candidateFence == nullptr) {
            continue;
        }
        if (SDL_QueryGPUFence(resources.gpuDevice, candidateFence)) {
            completedBatch[completedBatchCount++] = candidateFence;
            if (completedBatchCount == kCompletedBatchCapacity) {
                flushCompletedBatch();
            }
        } else {
            pendingFences[writeIndex++] = candidateFence;
        }
    }
    pendingFences.resize(writeIndex);
    flushCompletedBatch();
}

void enqueueOrReleaseRetiredSubmissionFence(
    GpuSimulationResources& resources,
    SDL_GPUFence* retiredFence
) noexcept {
    if (resources.gpuDevice == nullptr || retiredFence == nullptr) {
        return;
    }
    if (SDL_QueryGPUFence(resources.gpuDevice, retiredFence)) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &retiredFence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, retiredFence);
        return;
    }
    auto& pendingFences = resources.pendingRetiredSubmissionFences;
    pendingFences.push_back(retiredFence);
    if (pendingFences.size() > GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences) {
        const std::size_t excessFenceCount =
            pendingFences.size() - GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences;
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            pendingFences.data(),
            static_cast<std::uint32_t>(excessFenceCount)
        );
        for (std::size_t fenceIndex = 0U; fenceIndex < excessFenceCount; ++fenceIndex) {
            SDL_ReleaseGPUFence(resources.gpuDevice, pendingFences[fenceIndex]);
        }
        pendingFences.erase(
            pendingFences.begin(),
            pendingFences.begin() + static_cast<std::ptrdiff_t>(excessFenceCount)
        );
    }
}

void harvestCompletedReplayTimingSubmissions(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    bool waitForCompletion
) noexcept {
    if (resources.gpuDevice == nullptr || resources.pendingReplayTimingSubmissions.empty()) {
        return;
    }
    auto& pendingSubmissions = resources.pendingReplayTimingSubmissions;
    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < pendingSubmissions.size(); ++readIndex) {
        PendingReplayTimingSubmission entry = pendingSubmissions[readIndex];
        if (entry.submissionFence == nullptr) {
            continue;
        }
        std::uint64_t completionNanoseconds = 0ULL;
        bool waitedOnSubmissionFence = false;
        ObservedFenceCompletionStatus completionStatus = ObservedFenceCompletionStatus::InFlight;
        if (replayTimingObserver != nullptr) {
            completionStatus = replayTimingObserver->tryConsumeCompletionStatus(
                entry.submissionFence,
                waitForCompletion,
                completionNanoseconds
            );
        } else if (SDL_QueryGPUFence(resources.gpuDevice, entry.submissionFence)) {
            // Without an observer watching unsignaled->signaled transitions, an already-signaled
            // fence has an unknown completion instant and must not be recorded as GPU physics cost.
            completionStatus = ObservedFenceCompletionStatus::CompletedWithoutTimestamp;
        }
        if (completionStatus == ObservedFenceCompletionStatus::InFlight && waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &entry.submissionFence, 1U);
            completionNanoseconds = currentSteadyClockNanosecondsNow();
            waitedOnSubmissionFence = true;
            completionStatus = ObservedFenceCompletionStatus::CompletedWithTimestamp;
        }
        if (completionStatus == ObservedFenceCompletionStatus::InFlight) {
            pendingSubmissions[writeIndex++] = entry;
            continue;
        }
        if (completionStatus == ObservedFenceCompletionStatus::CompletedWithTimestamp &&
            entry.physicsEventCount > 0U &&
            completionNanoseconds > entry.dispatchStartSteadyClockNanoseconds) {
            const double elapsedMilliseconds =
                static_cast<double>(completionNanoseconds - entry.dispatchStartSteadyClockNanoseconds) * 1.0e-6;
            recordCompletedReplayFrameDuration(persistence, entry.physicsEventCount, elapsedMilliseconds);
        }
        if (entry.submissionFence != resources.pendingPlanetReadbackFence &&
            !isFenceReferencedByProbeRing(resources, entry.submissionFence)) {
            if (!waitedOnSubmissionFence) {
                SDL_WaitForGPUFences(resources.gpuDevice, true, &entry.submissionFence, 1U);
            }
            SDL_ReleaseGPUFence(resources.gpuDevice, entry.submissionFence);
        }
    }
    pendingSubmissions.resize(writeIndex);
}

void applyAuthoritativeSurfaceResetGrounding(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) noexcept {
    worldState.cameraState.surfacePositionMeters.y =
        worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters +
        worldState.cameraState.eyeHeightAboveSurfaceMeters;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    resources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    worldState.requiresGpuSurfaceReset = false;
}

SurfaceAnchorInteriorColumn sampleInitialPlanetHostInteriorColumn(
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    // Reuse the single authoritative host interior column contract against initialPlanetState
    // without mutating worldState.currentPlanetState if GPU reset upload fails (#134).
    std::swap(worldState.currentPlanetState, worldState.initialPlanetState);
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, surfaceAnchor);
    std::swap(worldState.currentPlanetState, worldState.initialPlanetState);
    return initialInteriorColumn;
}

PlanetResetPersistenceBackup capturePlanetResetPersistenceBackup(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept {
    discardPendingAsyncSurfaceCacheCapture(resources, persistence);
    PlanetResetPersistenceBackup persistenceBackup{};
    persistenceBackup.isValid = true;
    const auto currentPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.currentPlanetState.elapsedSimulationClock,
        worldState.currentPlanetState.elapsedTimeSeconds
    );
    const auto initialPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.initialPlanetState.elapsedSimulationClock,
        worldState.initialPlanetState.elapsedTimeSeconds
    );
    const bool currentPlanetDiffersFromInitial =
        !derivean::simulation::time::areSimulationClocksEqual(currentPlanetClock, initialPlanetClock) ||
        (worldState.currentPlanetState.completedStepCount != worldState.initialPlanetState.completedStepCount);
    if (currentPlanetDiffersFromInitial) {
        persistenceBackup.hasSavedCurrentPlanetState = true;
        persistenceBackup.savedCurrentPlanetState = std::move(worldState.currentPlanetState);
    }
    persistenceBackup.committedSimulationEvents = std::move(persistence.committedSimulationEvents);
    persistenceBackup.cachedOrbitalMacroEpoch = persistence.cachedOrbitalMacroEpoch;
    persistenceBackup.activeSurfaceBufferMacroEpoch = persistence.activeSurfaceBufferMacroEpoch;
    persistenceBackup.activePlanetSnapshotEpoch = persistence.activePlanetSnapshotEpoch;
    persistenceBackup.lastCapturedPlanetCompletedStepCount = persistence.lastCapturedPlanetCompletedStepCount;
    persistenceBackup.hasCapturedPlanetSynchronizedClock = persistence.hasCapturedPlanetSynchronizedClock;
    persistenceBackup.lastCapturedPlanetSynchronizedClock = persistence.lastCapturedPlanetSynchronizedClock;
    persistenceBackup.lastCapturedPlanetSynchronizedTimeSeconds = persistence.lastCapturedPlanetSyncedTimeSeconds;
    persistenceBackup.recordedPlanetCellSnapshots = std::move(persistence.recordedPlanetCellSnapshots);
    persistenceBackup.surfaceRegionCache = std::move(persistence.surfaceRegionCache);
    persistenceBackup.visitedRegionHistories = std::move(persistence.visitedRegionHistories);
    persistenceBackup.persistentModifiedSites = std::move(persistence.persistentModifiedSites);
    persistenceBackup.nextLocalModificationIdentifier = persistence.nextLocalModificationIdentifier;
    persistenceBackup.activeRegionHistory = std::move(persistence.activeRegionHistory);
    return persistenceBackup;
}

void restorePlanetResetPersistenceBackup(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* targetWorldState
) noexcept {
    PlanetResetPersistenceBackup& persistenceBackup = persistence.pendingPlanetResetPersistenceBackup;
    if (!persistenceBackup.isValid) {
        return;
    }
    if (targetWorldState != nullptr && persistenceBackup.hasSavedCurrentPlanetState) {
        targetWorldState->currentPlanetState = std::move(persistenceBackup.savedCurrentPlanetState);
    }
    persistence.committedSimulationEvents = std::move(persistenceBackup.committedSimulationEvents);
    persistence.cachedOrbitalMacroEpoch = persistenceBackup.cachedOrbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = persistenceBackup.activeSurfaceBufferMacroEpoch;
    persistence.activePlanetSnapshotEpoch = persistenceBackup.activePlanetSnapshotEpoch;
    persistence.lastCapturedPlanetCompletedStepCount = persistenceBackup.lastCapturedPlanetCompletedStepCount;
    persistence.hasCapturedPlanetSynchronizedClock = persistenceBackup.hasCapturedPlanetSynchronizedClock;
    persistence.lastCapturedPlanetSynchronizedClock = persistenceBackup.lastCapturedPlanetSynchronizedClock;
    persistence.lastCapturedPlanetSyncedTimeSeconds = persistenceBackup.lastCapturedPlanetSynchronizedTimeSeconds;
    persistence.recordedPlanetCellSnapshots = std::move(persistenceBackup.recordedPlanetCellSnapshots);
    persistence.surfaceRegionCache = std::move(persistenceBackup.surfaceRegionCache);
    persistence.visitedRegionHistories = std::move(persistenceBackup.visitedRegionHistories);
    persistence.persistentModifiedSites = std::move(persistenceBackup.persistentModifiedSites);
    persistence.nextLocalModificationIdentifier = persistenceBackup.nextLocalModificationIdentifier;
    persistence.activeRegionHistory = std::move(persistenceBackup.activeRegionHistory);
    persistenceBackup = PlanetResetPersistenceBackup{};
}

// Commits any pending GPU planet/surface resets onto `commandBuffer` before recording jumps, orbital warp,
// or live steps so same-frame Reset + Jump input preserves exact causal ordering (#91).
// Returns false if a pending planet or joint planet+surface reset fails to stage/record atomically onto
// `commandBuffer`, leaving `requiresGpuPlanetReset`, `requiresGpuSurfaceReset`, pending jumps, active GPU
// buffers, and committed epochs intact for retry (#134).
bool applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return !worldState.requiresGpuPlanetReset;
    }

    if (worldState.requiresGpuPlanetReset) {
        const bool needsJointSurfaceInitialization =
            worldState.requiresGpuSurfaceReset &&
            (resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration);

        const auto resetPlanetCellStates =
            engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        const auto resetPlanetMantleLayerStates =
            engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
        const SurfaceAnchorInteriorColumn resetAnchorInteriorColumn =
            sampleInitialPlanetHostInteriorColumn(worldState, worldState.surfaceAnchor);

        const std::uint32_t nextPlanetBufferIndex = selectWritablePlanetBufferIndex(resources);
        const std::uint32_t nextAnchorInteriorBufferIndex =
            selectWritableSurfaceAnchorInteriorBufferIndex(resources);
        const std::uint32_t nextSurfaceBufferIndex = selectWritableSurfaceBufferIndex(resources);
        const std::uint32_t nextBoundaryLedgerBufferIndex =
            selectWritableDomainBoundaryLedgerBufferIndex(resources);

        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroBoundaryLedger{};
        derivean::simulation::planet::PlanetContinuousSample resetAnchorSample{};
        engine::gpu::SurfacePlanetSpatialPatch resetSpatialPatch{};
        if (needsJointSurfaceInitialization) {
            if (resources.surfaceInitializeDomainsPipeline == nullptr ||
                resources.materialTableBuffer == nullptr ||
                resources.surfacePlanetPatchBuffer == nullptr ||
                resources.surfaceCellStateBuffers[nextSurfaceBufferIndex] == nullptr ||
                resources.domainBoundaryLedgerBuffers[nextBoundaryLedgerBufferIndex] == nullptr ||
                resources.ledgerUploadStagingBuffer == nullptr) {
                std::fprintf(
                    stderr,
                    "[render] Atomic GPU joint reset preflight failed; preserving pending reset for retry.\n"
                );
                return false;
            }
            resetAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.initialPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            resetSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.initialPlanetState,
                worldState.surfaceAnchor
            );
        }

        if (!uploadPlanetResetStateWithinCommandBuffer(
                commandBuffer,
                resources,
                nextPlanetBufferIndex,
                nextAnchorInteriorBufferIndex,
                resetPlanetCellStates,
                resetPlanetMantleLayerStates,
                resetAnchorInteriorColumn,
                needsJointSurfaceInitialization,
                nextBoundaryLedgerBufferIndex,
                needsJointSurfaceInitialization ? &zeroBoundaryLedger : nullptr,
                (needsJointSurfaceInitialization && resetSpatialPatch.hasSpatialSamples)
                    ? &resetSpatialPatch
                    : nullptr
            )) {
            std::fprintf(
                stderr,
                "[render] Atomic GPU reset upload failed; preserving pending reset for retry.\n"
            );
            return false;
        }

        if (needsJointSurfaceInitialization) {
            if (!dispatchSurfaceInitializeDomains(
                    commandBuffer,
                    resources,
                    worldState.planetConfiguration,
                    resetAnchorSample.specificEnthalpyEquivalentKelvin,
                    worldState.initialPlanetState.primaryFluidMaterial,
                    worldState.surfaceAnchor,
                    worldState.elapsedSimulationSeconds,
                    resetAnchorSample.fluidDepthMeters,
                    resetSpatialPatch.hasSpatialSamples ? &resetSpatialPatch : nullptr,
                    nextSurfaceBufferIndex,
                    false
                )) {
                std::fprintf(
                    stderr,
                    "[render] Atomic GPU joint surface initialization failed; preserving pending reset for retry.\n"
                );
                return false;
            }
        }

        if (resources.pendingPlanetReadbackFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
            if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
                !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
            }
            resources.pendingPlanetReadbackFence = nullptr;
            resources.pendingPlanetReadback = {};
        }

        FrameSubmissionRollbackSnapshot savedFrameSnapshot = persistence.pendingFrameSubmissionSnapshot;
        PlanetResetPersistenceBackup savedPersistenceBackup =
            capturePlanetResetPersistenceBackup(resources, persistence, worldState);

        beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
        if (resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex >=
            GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount) {
            resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
                resources.activeSurfaceAnchorInteriorBufferIndex;
        }
        resources.activePlanetBufferIndex = nextPlanetBufferIndex;
        resources.activeSurfaceAnchorInteriorBufferIndex = nextAnchorInteriorBufferIndex;
        const std::uint64_t resetPublishedGeneration = resources.nextPlanetReadbackGeneration++;
        resources.publishedPlanetReadbackGeneration = resetPublishedGeneration;
        savedFrameSnapshot.recordedPlanetReset = true;
        savedFrameSnapshot.planetResetPublishedGeneration = resetPublishedGeneration;
        const auto initialResetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            worldState.initialPlanetState.elapsedSimulationClock,
            worldState.initialPlanetState.elapsedTimeSeconds
        );
        resources.gpuPlanetCommittedClock = initialResetClock;
        resources.gpuPlanetCommittedElapsedSeconds = derivean::simulation::time::toTotalSeconds(initialResetClock);
        resources.gpuPlanetCommittedStepCount = worldState.initialPlanetState.completedStepCount;
        resources.planetContinuumStepDurationSeconds = 0.0;
        // Guarantee planet reset and any subsequent surface reset consume the exact same initial epoch (#75).
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.currentPlanetState.elapsedSimulationClock = initialResetClock;
        worldState.currentPlanetState.elapsedTimeSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        worldState.lastSynchronizedPlanetClock = initialResetClock;
        worldState.lastSyncedPlanetTimeSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
        persistence.pendingFrameSubmissionSnapshot = savedFrameSnapshot;
        persistence.pendingPlanetResetPersistenceBackup = std::move(savedPersistenceBackup);
        worldState.requiresGpuPlanetReset = false;

        if (needsJointSurfaceInitialization) {
            if (resources.protectedPreRecordSurfaceBufferIndex >= GpuSimulationResources::kSurfaceBufferSlotCount) {
                resources.protectedPreRecordSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
            }
            if (resources.protectedPreRecordDomainBoundaryLedgerBufferIndex >=
                GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount) {
                resources.protectedPreRecordDomainBoundaryLedgerBufferIndex =
                    resources.activeDomainBoundaryLedgerBufferIndex;
            }
            resources.activeSurfaceBufferIndex = nextSurfaceBufferIndex;
            resources.activeDomainBoundaryLedgerBufferIndex = nextBoundaryLedgerBufferIndex;
            resources.domainShiftRemainderEastMeters.fill(0.0);
            resources.domainShiftRemainderNorthMeters.fill(0.0);
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            resources.surfaceResetDomainsInitializedAnchorGeneration = worldState.surfaceAnchorGeneration;
            persistence.pendingFrameSubmissionSnapshot.recordedSurfaceResetInitialization = true;
            return true;
        }
    }

    if (worldState.requiresGpuSurfaceReset) {
        const bool domainsAlreadyInitializedForGeneration =
            (resources.surfaceResetDomainsInitializedAnchorGeneration == worldState.surfaceAnchorGeneration);
        const bool surfaceResetPendingOnThisCommandBuffer =
            (resources.activeRecordingCommandBuffer == commandBuffer) &&
            persistence.pendingFrameSubmissionSnapshot.isValid &&
            persistence.pendingFrameSubmissionSnapshot.commandBuffer == commandBuffer &&
            persistence.pendingFrameSubmissionSnapshot.recordedSurfaceResetInitialization;

        if (!domainsAlreadyInitializedForGeneration) {
            const auto resetAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            const engine::gpu::SurfacePlanetSpatialPatch resetSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor
            );
            const SurfaceAnchorInteriorColumn resetSurfaceInteriorColumn =
                sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
            if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
                    resources,
                    worldState.planetConfiguration,
                    resetAnchorSample.specificEnthalpyEquivalentKelvin,
                    worldState.currentPlanetState.primaryFluidMaterial,
                    worldState.surfaceAnchor,
                    worldState.elapsedSimulationSeconds,
                    resetAnchorSample.fluidDepthMeters,
                    resetSpatialPatch.hasSpatialSamples ? &resetSpatialPatch : nullptr,
                    resetSurfaceInteriorColumn,
                    true
                )) {
                worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
                worldState.playerLocomotion.isGrounded = false;
                return true;
            }
            resources.domainShiftRemainderEastMeters.fill(0.0);
            resources.domainShiftRemainderNorthMeters.fill(0.0);
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            FrameSubmissionRollbackSnapshot preservedFrameSnapshot = persistence.pendingFrameSubmissionSnapshot;
            PlanetResetPersistenceBackup preservedPersistenceBackup =
                std::move(persistence.pendingPlanetResetPersistenceBackup);
            resetSurfaceRegionPersistence(persistence, worldState, false, &resources);
            persistence.pendingFrameSubmissionSnapshot = preservedFrameSnapshot;
            persistence.pendingPlanetResetPersistenceBackup = std::move(preservedPersistenceBackup);
            resources.surfaceResetDomainsInitializedAnchorGeneration = worldState.surfaceAnchorGeneration;
        } else if (surfaceResetPendingOnThisCommandBuffer) {
            // Surface initialization was recorded on this still-open command buffer; defer probe
            // grounding until this command buffer submits and publishes its probe result (#134).
            return true;
        }
        // Defer publishing reset grounding and height until an authoritative GPU readback succeeds for the
        // new anchor generation (#112 P2).
        if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
            worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            worldState.playerLocomotion.isGrounded = false;
            return true;
        }
        applyAuthoritativeSurfaceResetGrounding(resources, worldState);
    }

    return true;
}

void capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds = 0.0
) noexcept {
    if (commandBuffer == nullptr) {
        return;
    }
    auto& snapshot = persistence.pendingFrameSubmissionSnapshot;
    const bool staleResetSnapshotOnReusedPointer =
        snapshot.isValid &&
        snapshot.commandBuffer == commandBuffer &&
        snapshot.recordedPlanetReset &&
        resources.activeRecordingCommandBuffer != commandBuffer;
    if (snapshot.isValid && snapshot.commandBuffer == commandBuffer && !staleResetSnapshotOnReusedPointer) {
        return;
    }
    if (snapshot.isValid && snapshot.commandBuffer != commandBuffer) {
        snapshot.isValid = false;
        if (persistence.committedSimulationEvents.eventRuns.size() >
            persistence.committedSimulationEvents.maximumRetainedEventRuns) {
            compactCommittedSimulationEventLedger(persistence);
        }
    }
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }

    const auto resolvedWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const auto resolvedGpuCommittedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
    );
    const auto resolvedWorldSynchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );

    derivean::simulation::time::SimulationClock preRecordElapsedSimulationClock = resolvedWorldClock;
    std::uint64_t preRecordCompletedSimulationSteps = worldState.completedSimulationSteps;
    if (preAppliedStepDeltaSeconds > 0.0) {
        const auto reconstructedElapsedSimulationClock =
            derivean::simulation::time::clampNonNegativeSimulationClock(
                derivean::simulation::time::advanceSimulationClock(resolvedWorldClock, -preAppliedStepDeltaSeconds)
            );
        const std::uint64_t reconstructedCompletedSimulationSteps =
            (worldState.completedSimulationSteps > 0ULL) ? (worldState.completedSimulationSteps - 1ULL) : 0ULL;
        const double clockMatchToleranceSeconds =
            derivean::simulation::astronomy::computeEpochTransitionToleranceSeconds(
                reconstructedElapsedSimulationClock,
                derivean::simulation::time::toTotalSeconds(reconstructedElapsedSimulationClock)
            );
        if (resources.gpuPlanetCommittedStepCount == reconstructedCompletedSimulationSteps &&
            std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
                resolvedGpuCommittedClock, reconstructedElapsedSimulationClock
            )) <= clockMatchToleranceSeconds) {
            preRecordElapsedSimulationClock = resolvedGpuCommittedClock;
        } else {
            preRecordElapsedSimulationClock = reconstructedElapsedSimulationClock;
        }
        preRecordCompletedSimulationSteps = reconstructedCompletedSimulationSteps;
    }

    snapshot.isValid = true;
    snapshot.commandBuffer = commandBuffer;
    snapshot.worldState = &worldState;
    snapshot.worldElapsedSimulationClock = preRecordElapsedSimulationClock;
    snapshot.worldElapsedSimulationSeconds =
        derivean::simulation::time::toTotalSeconds(preRecordElapsedSimulationClock);
    snapshot.worldCompletedSimulationSteps = preRecordCompletedSimulationSteps;
    snapshot.worldMicroStepAccumulatorSeconds = worldState.microStepAccumulatorSeconds;
    snapshot.worldPendingSingleStepCount = worldState.pendingSingleStepCount;
    snapshot.worldPendingOrbitalWarpSeconds = worldState.pendingOrbitalWarpSeconds;
    snapshot.worldPendingContinuousOrbitalWarpSeconds = worldState.pendingContinuousOrbitalWarpSeconds;
    snapshot.worldIsPendingOrbitalWarpGeological = worldState.isPendingOrbitalWarpGeological;
    snapshot.worldOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    snapshot.worldPendingRadiativeTimeJumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
    snapshot.worldPendingGpuShiftEastMeters = worldState.pendingGpuShiftEastMeters;
    snapshot.worldPendingGpuShiftNorthMeters = worldState.pendingGpuShiftNorthMeters;
    snapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
    snapshot.worldActiveViewMode = worldState.activeViewMode;
    snapshot.worldRequiresGpuPlanetReset = worldState.requiresGpuPlanetReset;
    snapshot.worldRequiresGpuSurfaceReset = worldState.requiresGpuSurfaceReset;
    snapshot.worldLastSynchronizedPlanetClock = resolvedWorldSynchronizedPlanetClock;
    snapshot.worldLastSynchronizedPlanetTimeSeconds =
        derivean::simulation::time::toTotalSeconds(resolvedWorldSynchronizedPlanetClock);
    snapshot.worldActiveSurfaceBufferMacroEpoch = worldState.activeSurfaceBufferMacroEpoch;
    snapshot.worldPlayerVerticalVelocityMetersPerSecond = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    snapshot.worldPlayerIsGrounded = worldState.playerLocomotion.isGrounded;
    snapshot.recordedPlanetReset = false;
    snapshot.recordedSurfaceResetInitialization = false;
    snapshot.planetResetPublishedGeneration = 0ULL;
    snapshot.committedSimulationEventCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    snapshot.hasCommittedEventTailRecordedClock = !persistence.committedSimulationEvents.eventRuns.empty();
    snapshot.committedEventTailRecordedClock = snapshot.hasCommittedEventTailRecordedClock
        ? persistence.committedSimulationEvents.eventRuns.back().latestRecordedStartClock
        : derivean::simulation::time::SimulationClock{};
    snapshot.activePlanetBufferIndex = resources.activePlanetBufferIndex;
    snapshot.gpuPlanetCommittedClock = resolvedGpuCommittedClock;
    snapshot.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resolvedGpuCommittedClock);
    snapshot.gpuPlanetCommittedStepCount = resources.gpuPlanetCommittedStepCount;
    snapshot.planetContinuumStepDurationSeconds = resources.planetContinuumStepDurationSeconds;
    snapshot.deferredPlanetReadbackRequested = resources.deferredPlanetReadbackRequested;
    snapshot.publishedPlanetReadbackGeneration = resources.publishedPlanetReadbackGeneration;
    snapshot.nextPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration;
    snapshot.surfaceResetDomainsInitializedAnchorGeneration = resources.surfaceResetDomainsInitializedAnchorGeneration;
    snapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    snapshot.activeDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    snapshot.activeSurfaceAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    resources.protectedPreRecordSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    snapshot.domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
    snapshot.domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
    snapshot.nextProbeBufferIndex = resources.nextProbeBufferIndex;
    snapshot.deferReplayWorkThisFrame = persistence.replayState.deferReplayWorkThisFrame;
    snapshot.activeRegionAppliedShiftCount = persistence.activeRegionHistory.appliedShifts.size();
    snapshot.activeRegionCurrentAnchor = persistence.activeRegionHistory.currentAnchor;
    snapshot.persistentSiteMaterializationStates.clear();
    snapshot.persistentSiteMaterializedModificationCounts.clear();
    snapshot.persistentSitePendingOrbitalWarpEventCounts.clear();
    snapshot.persistentSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
    snapshot.persistentSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    snapshot.persistentSitePendingOrbitalWarpEventCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        snapshot.persistentSiteMaterializationStates.push_back(site.domainMaterializationState);
        snapshot.persistentSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
        snapshot.persistentSitePendingOrbitalWarpEventCounts.push_back(
            computeCommittedSimulationEventCount(site.pendingOrbitalWarpEvents)
        );
    }
}

void commitPendingFrameSubmission(SurfaceRegionPersistenceState& persistence) noexcept {
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }
    compactCommittedSimulationEventLedger(persistence);
}

void rollbackPendingFrameSubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState
) noexcept {
    const FrameSubmissionRollbackSnapshot snapshot = persistence.pendingFrameSubmissionSnapshot;
    if (!snapshot.isValid) {
        return;
    }
    engine::world::SimulationWorldState* targetWorldState =
        (worldState != nullptr) ? worldState : snapshot.worldState;
    if (targetWorldState != nullptr) {
        engine::world::setWorldSimulationClock(*targetWorldState, snapshot.worldElapsedSimulationClock);
        targetWorldState->completedSimulationSteps = snapshot.worldCompletedSimulationSteps;
        targetWorldState->microStepAccumulatorSeconds = snapshot.worldMicroStepAccumulatorSeconds;
        targetWorldState->pendingSingleStepCount = snapshot.worldPendingSingleStepCount;
        targetWorldState->pendingOrbitalWarpSeconds = snapshot.worldPendingOrbitalWarpSeconds;
        targetWorldState->pendingContinuousOrbitalWarpSeconds = snapshot.worldPendingContinuousOrbitalWarpSeconds;
        targetWorldState->isPendingOrbitalWarpGeological = snapshot.worldIsPendingOrbitalWarpGeological;
        targetWorldState->orbitalMacroEpoch = snapshot.worldOrbitalMacroEpoch;
        targetWorldState->pendingRadiativeTimeJumpSeconds = snapshot.worldPendingRadiativeTimeJumpSeconds;
        targetWorldState->pendingGpuShiftEastMeters = snapshot.worldPendingGpuShiftEastMeters;
        targetWorldState->pendingGpuShiftNorthMeters = snapshot.worldPendingGpuShiftNorthMeters;
        targetWorldState->pendingSurfaceTransition = snapshot.worldPendingSurfaceTransition;
        targetWorldState->activeViewMode = snapshot.worldActiveViewMode;
        if (snapshot.recordedPlanetReset) {
            targetWorldState->requiresGpuPlanetReset = snapshot.worldRequiresGpuPlanetReset;
            targetWorldState->lastSynchronizedPlanetClock = snapshot.worldLastSynchronizedPlanetClock;
            targetWorldState->lastSyncedPlanetTimeSeconds = snapshot.worldLastSynchronizedPlanetTimeSeconds;
            targetWorldState->activeSurfaceBufferMacroEpoch = snapshot.worldActiveSurfaceBufferMacroEpoch;
        }
        if (snapshot.recordedPlanetReset || snapshot.recordedSurfaceResetInitialization) {
            targetWorldState->requiresGpuSurfaceReset = snapshot.worldRequiresGpuSurfaceReset;
            targetWorldState->playerLocomotion.verticalVelocityMetersPerSecond =
                snapshot.worldPlayerVerticalVelocityMetersPerSecond;
            targetWorldState->playerLocomotion.isGrounded = snapshot.worldPlayerIsGrounded;
        }
    }
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        restorePlanetResetPersistenceBackup(persistence, targetWorldState);
    } else {
        truncateCommittedSimulationEventLedger(
            persistence.committedSimulationEvents,
            snapshot.committedSimulationEventCount,
            snapshot.hasCommittedEventTailRecordedClock,
            snapshot.committedEventTailRecordedClock
        );
        if (persistence.activeRegionHistory.appliedShifts.size() > snapshot.activeRegionAppliedShiftCount) {
            persistence.activeRegionHistory.appliedShifts.resize(snapshot.activeRegionAppliedShiftCount);
        }
        persistence.activeRegionHistory.currentAnchor = snapshot.activeRegionCurrentAnchor;
        const std::size_t restoreSiteCount = std::min(
            snapshot.persistentSiteMaterializationStates.size(),
            persistence.persistentModifiedSites.size()
        );
        for (std::size_t siteIndex = 0U; siteIndex < restoreSiteCount; ++siteIndex) {
            persistence.persistentModifiedSites[siteIndex].domainMaterializationState =
                snapshot.persistentSiteMaterializationStates[siteIndex];
            if (siteIndex < snapshot.persistentSiteMaterializedModificationCounts.size()) {
                persistence.persistentModifiedSites[siteIndex].materializedModificationCountPerDomain =
                    snapshot.persistentSiteMaterializedModificationCounts[siteIndex];
            }
            if (siteIndex < snapshot.persistentSitePendingOrbitalWarpEventCounts.size()) {
                truncateCommittedSimulationEventLedger(
                    persistence.persistentModifiedSites[siteIndex].pendingOrbitalWarpEvents,
                    snapshot.persistentSitePendingOrbitalWarpEventCounts[siteIndex]
                );
            }
        }
    }
    resources.activePlanetBufferIndex = snapshot.activePlanetBufferIndex;
    resources.gpuPlanetCommittedClock = snapshot.gpuPlanetCommittedClock;
    resources.gpuPlanetCommittedElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.gpuPlanetCommittedStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.preRecordPlanetClock = snapshot.gpuPlanetCommittedClock;
    resources.preRecordPlanetElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.preRecordPlanetStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.planetContinuumStepDurationSeconds = snapshot.planetContinuumStepDurationSeconds;
    resources.preRecordPlanetContinuumStepDurationSeconds = snapshot.planetContinuumStepDurationSeconds;
    resources.deferredPlanetReadbackRequested = snapshot.deferredPlanetReadbackRequested;
    if (snapshot.recordedPlanetReset &&
        resources.publishedPlanetReadbackGeneration == snapshot.planetResetPublishedGeneration) {
        resources.publishedPlanetReadbackGeneration = snapshot.publishedPlanetReadbackGeneration;
    }
    resources.nextPlanetReadbackGeneration =
        std::max(snapshot.nextPlanetReadbackGeneration, resources.publishedPlanetReadbackGeneration + 1ULL);
    if (snapshot.recordedPlanetReset || snapshot.recordedSurfaceResetInitialization) {
        resources.surfaceResetDomainsInitializedAnchorGeneration =
            snapshot.surfaceResetDomainsInitializedAnchorGeneration;
    }
    resources.activeSurfaceBufferIndex = snapshot.activeSurfaceBufferIndex;
    resources.activeDomainBoundaryLedgerBufferIndex = snapshot.activeDomainBoundaryLedgerBufferIndex;
    resources.activeSurfaceAnchorInteriorBufferIndex = snapshot.activeSurfaceAnchorInteriorBufferIndex;
    resources.domainShiftRemainderEastMeters = snapshot.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = snapshot.domainShiftRemainderNorthMeters;
    resources.nextProbeBufferIndex = snapshot.nextProbeBufferIndex;
    persistence.replayState.deferReplayWorkThisFrame = snapshot.deferReplayWorkThisFrame;
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }
}

void dispatchRadiativeTimeJumpOnResources(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr ||
        !std::isfinite(jumpDeltaSeconds) || jumpDeltaSeconds <= 0.0) {
        return;
    }
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState)) {
        return;
    }

    const bool activeSurfaceIsCurrent = worldState.orbitalMacroEpoch == persistence.activeSurfaceBufferMacroEpoch;
    const bool hasUnsyncedLiveSurfaceShift =
        activeSurfaceIsCurrent &&
        !persistence.replayState.isActive &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const engine::voxel::SurfaceAnchor& committedSurfaceAnchor =
        hasUnsyncedLiveSurfaceShift ? persistence.activeRegionHistory.currentAnchor : worldState.surfaceAnchor;

    // Decompose into canonical deterministic macro-step quanta (#80, #83) so 1x(+10y), 10x(+1y),
    // and visible orbital time-warp execute the exact same sequence of canonical steps.
    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    double remainingSeconds = jumpDeltaSeconds;
    while (remainingSeconds > 1.0e-9) {
        const auto stepStartClock = engine::world::resolveWorldSimulationClock(worldState);
        const double stepSeconds =
            derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
                orbitConfiguration, stepStartClock, remainingSeconds
            );
        if (!std::isfinite(stepSeconds) || stepSeconds <= 0.0) {
            break;
        }
        const double stepStartSeconds = derivean::simulation::time::toTotalSeconds(stepStartClock);
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        worldState.completedSimulationSteps += 1ULL;
        const CommittedSimulationEvent committedJumpEvent = appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            CommittedSimulationEvent{stepStartSeconds, stepSeconds, true, stepStartClock}
        );
        if (persistence.committedSimulationEvents.eventRuns.size() >
            persistence.committedSimulationEvents.maximumRetainedEventRuns) {
            compactCommittedSimulationEventLedger(persistence);
        }

        dispatchPlanetRadiativeCoolingPass(
            commandBuffer,
            resources,
            worldState,
            stepStartClock,
            stepSeconds
        );
        const bool hasUninitializedSurfaceReset =
            worldState.requiresGpuSurfaceReset &&
            resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration;
        if (activeSurfaceIsCurrent && !persistence.replayState.isActive && !hasUninitializedSurfaceReset) {
            dispatchSurfaceRadiativeCoolingPassWithClock(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                committedJumpEvent.startElapsedClock,
                committedJumpEvent.deltaSeconds
            );
        }
        remainingSeconds -= stepSeconds;
    }
}

} // namespace

// Waits (when waitForCompletion is true) or polls either a single ring slot (full-ring recycling in
// dispatchFrameSimulation) or all 4 probe ring slots (pollCompletedReadbacks). Both call sites share
// this exact generation-gated publishing rule and shared-fence cleanup so stale pre-reanchor probes
// can never overwrite a freshly translated collision map (#110 P1).
bool harvestCompletedProbeSlots(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion,
    std::uint32_t singleSlot
) noexcept {
    if (resources.gpuDevice == nullptr) {
        return false;
    }

    const std::uint32_t startSlot =
        (singleSlot < GpuSimulationResources::kProbeRingSlotCount) ? singleSlot : 0U;
    const std::uint32_t endSlot =
        (singleSlot < GpuSimulationResources::kProbeRingSlotCount)
            ? (singleSlot + 1U)
            : static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);

    std::uint64_t bestReadySequence = resources.publishedProbeSequence;
    std::uint32_t bestReadySlot = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);
    std::uint64_t maxRetiredSequence = resources.publishedProbeSequence;
    std::array<bool, GpuSimulationResources::kProbeRingSlotCount> readyMask{};

    for (std::uint32_t slot = startSlot; slot < endSlot; ++slot) {
        SDL_GPUFence* fence = resources.probeFences[slot];
        if (fence == nullptr) {
            continue;
        }
        bool ready = false;
        if (waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            ready = true;
        } else {
            ready = SDL_QueryGPUFence(resources.gpuDevice, fence);
        }
        if (ready) {
            readyMask[slot] = true;
            maxRetiredSequence = std::max(maxRetiredSequence, resources.probeSequences[slot]);
            if (resources.probeSlotMeta[slot].anchorGeneration == worldState.surfaceAnchorGeneration &&
                resources.probeSequences[slot] > bestReadySequence) {
                bestReadySequence = resources.probeSequences[slot];
                bestReadySlot = slot;
            }
        }
    }

    bool published = false;
    if (bestReadySlot < GpuSimulationResources::kProbeRingSlotCount &&
        resources.probeDownloadBuffers[bestReadySlot] != nullptr) {
        if (void* mappedProbe = SDL_MapGPUTransferBuffer(
                resources.gpuDevice, resources.probeDownloadBuffers[bestReadySlot], false)) {
            std::memcpy(&resources.latestProbeResult, mappedProbe, engine::gpu::kGpuSurfaceProbeGpuByteSize);
            SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.probeDownloadBuffers[bestReadySlot]);
            const auto& meta = resources.probeSlotMeta[bestReadySlot];
            resources.latestProbeResult.hasRayMetadata = true;
            resources.latestProbeResult.hasCrosshairRaySample = true;
            resources.latestProbeResult.probeAnchorGeneration = meta.anchorGeneration;
            resources.latestProbeResult.probeRayOriginX = meta.rayOriginMeters.x;
            resources.latestProbeResult.probeRayOriginY = meta.rayOriginMeters.y;
            resources.latestProbeResult.probeRayOriginZ = meta.rayOriginMeters.z;
            resources.latestProbeResult.probeRayDirX = meta.rayDirectionUnit.x;
            resources.latestProbeResult.probeRayDirY = meta.rayDirectionUnit.y;
            resources.latestProbeResult.probeRayDirZ = meta.rayDirectionUnit.z;
            resources.latestProbeResult.domain3RemainderEastMeters = meta.domain3RemainderEastMeters;
            resources.latestProbeResult.domain3RemainderNorthMeters = meta.domain3RemainderNorthMeters;
            resources.publishedProbeSequence = maxRetiredSequence;
            worldState.latestSurfaceProbeResult = resources.latestProbeResult;
            if (worldState.requiresGpuSurfaceReset &&
                resources.surfaceResetDomainsInitializedAnchorGeneration == worldState.surfaceAnchorGeneration) {
                applyAuthoritativeSurfaceResetGrounding(resources, worldState);
            }
            published = true;
        }
    } else if (maxRetiredSequence > resources.publishedProbeSequence) {
        resources.publishedProbeSequence = maxRetiredSequence;
    }

    for (std::uint32_t slot = startSlot; slot < endSlot; ++slot) {
        if (!readyMask[slot]) {
            continue;
        }
        SDL_GPUFence* fence = resources.probeFences[slot];
        resources.probeFences[slot] = nullptr;
        resources.probeSequences[slot] = 0ULL;
        if (fence != nullptr &&
            fence != resources.pendingPlanetReadbackFence &&
            !isFenceReferencedByProbeRing(resources, fence) &&
            !isFenceReferencedByReplayTiming(resources, fence)) {
            if (!waitForCompletion) {
                // Zero-stall wait on an already-signaled fence so SDL3 D3D12 purges completed
                // submittedCommandBuffers before returning the fence to availableFences (#107).
                SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            }
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }
    }
    return published;
}

GpuSimulationEngine::~GpuSimulationEngine() {
    shutdown();
}

bool GpuSimulationEngine::initialize(
    const device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState
) {
    // Validate canonical Pass DAG invariants (cycles + mandatory Equilibration) before creating GPU pipelines.
    const auto planetGraph = derivean::simulation::pipeline::buildCanonicalPlanetStepGraph();
    const auto jumpGraph = derivean::simulation::pipeline::buildCanonicalRadiativeJumpGraph();
    const auto surfaceGraph = derivean::simulation::pipeline::buildCanonicalSurfaceStepGraph();
    if (!planetGraph.isValid || !jumpGraph.isValid || !surfaceGraph.isValid) {
        return false;
    }
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources_)) {
        return false;
    }
    replayTimingObserver_.configureDevice(resources_.gpuDevice);
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    const auto initialWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const double initialWorldElapsedSeconds = derivean::simulation::time::toTotalSeconds(initialWorldClock);
    resources_.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    resources_.activeRecordingCommandBuffer = nullptr;
    resources_.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources_.protectedPreRecordSurfaceBufferIndex = GpuSimulationResources::kSurfaceBufferSlotCount;
    resources_.protectedPreRecordDomainBoundaryLedgerBufferIndex =
        GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
    resources_.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
        GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
    resources_.preRecordPlanetClock = initialWorldClock;
    resources_.preRecordPlanetElapsedSeconds = initialWorldElapsedSeconds;
    resources_.preRecordPlanetStepCount = worldState.completedSimulationSteps;
    resources_.preRecordPlanetContinuumStepDurationSeconds = 0.0;
    resources_.gpuPlanetCommittedClock = initialWorldClock;
    resources_.gpuPlanetCommittedElapsedSeconds = initialWorldElapsedSeconds;
    resources_.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
    resources_.planetContinuumStepDurationSeconds = 0.0;
    if (!publishAuthoritativeGpuOriginFootProbe(resources_, worldState, false)) {
        shutdown();
        return false;
    }
    resetSurfaceRegionPersistence(persistence_, worldState, true, &resources_);
    return true;
}

void GpuSimulationEngine::shutdown() noexcept {
    replayTimingObserver_.stop();
    discardPendingAsyncSurfaceCacheCapture(resources_, persistence_);
    releaseGpuSimulationResources(resources_);
    persistence_ = SurfaceRegionPersistenceState{};
}

void GpuSimulationEngine::preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState) {
    harvestCompletedReplayTimingSubmissions(resources_, persistence_, &replayTimingObserver_, false);
    simulation::preparePendingSurfaceTransition(resources_, persistence_, worldState);
}

void GpuSimulationEngine::beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);
}

void GpuSimulationEngine::dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) const noexcept {
    simulation::dispatchTwoWaySurfaceCoupling(commandBuffer, resources_);
}

void GpuSimulationEngine::dispatchRadiativeTimeJump(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    dispatchRadiativeTimeJumpOnResources(commandBuffer, resources_, persistence_, worldState, jumpDeltaSeconds);
}

std::uint32_t GpuSimulationEngine::dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double frameDeltaSeconds,
    std::uint32_t maxMacroStepsPerFrame
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr ||
        worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe || maxMacroStepsPerFrame == 0U) {
        return 0U;
    }

    const double addedContinuousWarpSeconds =
        (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0)
            ? (worldState.orbitalWarpRateSecondsPerRealSecond * std::clamp(frameDeltaSeconds, 0.0, 0.1))
            : 0.0;

    const double candidatePendingOrbitalWarpSeconds =
        worldState.pendingOrbitalWarpSeconds + addedContinuousWarpSeconds;
    if (candidatePendingOrbitalWarpSeconds <= 1.0e-9) {
        return 0U;
    }

    const double candidatePendingContinuousWarpSeconds =
        worldState.pendingContinuousOrbitalWarpSeconds + addedContinuousWarpSeconds;
    const bool candidateIsPendingOrbitalWarpGeological =
        worldState.isPendingOrbitalWarpGeological ||
        derivean::simulation::astronomy::isGeologicalWarpDurationSeconds(
            worldState.orbitalWarpRateSecondsPerRealSecond
        );

    // Check whether at least one canonical step is ready before touching GPU resets or capturing a
    // rollback snapshot. Both continuous warp rates and discrete geological jumps (>= 100 y, including
    // boundary-clamped remainders < 100 y) hold sub-quantum credits in pendingOrbitalWarpSeconds so
    // every executed step follows ONE strictly rate- and chunking-independent epoch schedule (#97, #107).
    const double firstStepSeconds =
        engine::world::computeReadyOrbitalWarpStepSeconds(
            worldState,
            candidatePendingOrbitalWarpSeconds,
            candidatePendingContinuousWarpSeconds,
            candidateIsPendingOrbitalWarpGeological
        );
    if (!std::isfinite(firstStepSeconds) || firstStepSeconds <= 0.0) {
        if (addedContinuousWarpSeconds > 0.0) {
            capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
            worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
            worldState.pendingContinuousOrbitalWarpSeconds = candidatePendingContinuousWarpSeconds;
            worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;
        }
        return 0U;
    }

    // Capture pre-reset/pre-warp host clock/scheduler/epoch state and commit any pending reset before
    // encoding orbital warp passes so any upload or submission failure rolls back atomically (#91, #107, #134).
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState)) {
        return 0U;
    }
    worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
    worldState.pendingContinuousOrbitalWarpSeconds = candidatePendingContinuousWarpSeconds;
    worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;

    // Express the frame allowance in full-grid diffusion passes on the default globe. On finer grids
    // each pass spends proportionally more. On coarser grids retain the cap on recorded passes.
    constexpr std::uint64_t referencePlanetCellCount = 40'962ULL;
    constexpr std::uint64_t maximumEquivalentDiffusionPassesPerFrame = 160ULL;
    constexpr std::uint64_t frameWorkLimit = maximumEquivalentDiffusionPassesPerFrame * referencePlanetCellCount;
    constexpr std::uint64_t radiativePassWeight = 4ULL;
    const std::uint64_t chargedCellCount = std::max<std::uint64_t>(referencePlanetCellCount, resources_.planetCellCount);
    std::uint64_t recordedWork = 0ULL;
    std::uint32_t executedSteps = 0U;
    double stepSeconds = firstStepSeconds;
    while (executedSteps < maxMacroStepsPerFrame && std::isfinite(stepSeconds) && stepSeconds > 0.0) {
        const std::uint32_t diffusionPassCount =
            preparePlanetMantleDiffusionStages(resources_, worldState.planetConfiguration, stepSeconds);
        const std::uint64_t stepWork = chargedCellCount * (radiativePassWeight + diffusionPassCount);
        // A whole canonical quantum is the minimum unit of progress, even on a grid where it alone
        // exceeds the allowance. Deferred quanta keep their duration and queued simulation time.
        if (executedSteps > 0U && recordedWork + stepWork > frameWorkLimit) {
            break;
        }
        recordedWork += stepWork;

        const auto stepStartClock = engine::world::resolveWorldSimulationClock(worldState);
        const double remainderSnapToleranceSeconds =
            derivean::simulation::astronomy::computeStepAlignmentToleranceSeconds(stepStartClock, stepSeconds);
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        worldState.completedSimulationSteps += 1ULL;
        const double remainingPendingSeconds = worldState.pendingOrbitalWarpSeconds - stepSeconds;
        if (remainingPendingSeconds <= remainderSnapToleranceSeconds) {
            worldState.pendingOrbitalWarpSeconds = 0.0;
            worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
            worldState.isPendingOrbitalWarpGeological = false;
        } else {
            worldState.pendingOrbitalWarpSeconds = remainingPendingSeconds;
            // Spend explicitly queued time first. A paused jump leaves whole continuous credits queued.
            worldState.pendingContinuousOrbitalWarpSeconds =
                std::min(worldState.pendingContinuousOrbitalWarpSeconds, remainingPendingSeconds);
        }

        dispatchPlanetRadiativeCoolingPass(commandBuffer, resources_, worldState, stepStartClock, stepSeconds);
        recordOrbitalMacroWarpStepForPersistentSites(persistence_, stepStartClock, stepSeconds);
        ++executedSteps;

        if (executedSteps >= maxMacroStepsPerFrame || worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
            break;
        }
        stepSeconds = engine::world::computeReadyOrbitalWarpStepSeconds(
            worldState,
            worldState.pendingOrbitalWarpSeconds,
            worldState.pendingContinuousOrbitalWarpSeconds,
            worldState.isPendingOrbitalWarpGeological
        );
    }

    if (executedSteps > 0U) {
        worldState.orbitalMacroEpoch += 1ULL;
        resources_.deferredPlanetReadbackRequested = true;
    }
    return executedSteps;
}

bool GpuSimulationEngine::downloadActiveSurfaceStates(
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
) const {
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, true);
    return simulation::downloadActiveSurfaceStates(resources_, outStates);
}

bool GpuSimulationEngine::downloadActivePlanetAndMantleStates(
    std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
    std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputPlanetMantleLayerStates
) const {
    if (resources_.gpuDevice == nullptr || resources_.planetCellCount == 0U) {
        return false;
    }
    outputPlanetCellStates.resize(resources_.planetCellCount);
    outputPlanetMantleLayerStates.resize(resources_.planetCellCount);
    const std::uint32_t planetStateByteCount =
        resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    return simulation::downloadPlanetStateAndMantleBlocking(
        resources_,
        resources_.activePlanetBufferIndex,
        outputPlanetCellStates.data(),
        planetStateByteCount,
        outputPlanetMantleLayerStates.data(),
        mantleLayerByteCount
    );
}

bool GpuSimulationEngine::uploadSurfaceStatesBlocking(std::span<const engine::gpu::GpuSurfaceCellState> states) {
    return uploadActiveSurfaceStatesBlocking(resources_, states);
}

bool GpuSimulationEngine::downloadSurfaceBoundaryLedger(
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) const {
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, true);
    return simulation::downloadSurfaceBoundaryLedger(resources_, outLedger);
}

bool GpuSimulationEngine::uploadSurfaceBoundaryLedgerBlocking(
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) {
    return simulation::uploadSurfaceBoundaryLedgerBlocking(resources_, ledger);
}

bool GpuSimulationEngine::syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState) {
    return simulation::syncCurrentPlanetStateBlocking(resources_, worldState);
}

bool GpuSimulationEngine::applyLocalSurfaceModification(
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceLocalModification& modification
) {
    return simulation::commitLocalSurfaceModification(resources_, persistence_, worldState, modification);
}

std::size_t GpuSimulationEngine::retainedShiftHistoryBytes() const noexcept {
    return simulation::computeRetainedShiftHistoryBytes(persistence_);
}

ResidentReplayMemoryAccounting GpuSimulationEngine::residentReplayMemoryAccounting() const noexcept {
    return simulation::computeResidentReplayMemoryAccounting(persistence_);
}

void dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }

    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState, stepDeltaSeconds);
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState)) {
        if (stepDeltaSeconds > 0.0) {
            const auto currentWorldClock = engine::world::resolveWorldSimulationClock(worldState);
            engine::world::setWorldSimulationClock(
                worldState,
                derivean::simulation::time::clampNonNegativeSimulationClock(
                    derivean::simulation::time::advanceSimulationClock(currentWorldClock, -stepDeltaSeconds)
                )
            );
            if (worldState.completedSimulationSteps > 0ULL) {
                worldState.completedSimulationSteps -= 1ULL;
            }
        }
        resources.lastDispatchedIncludedProbe = false;
        resources.lastDispatchedIncludedPlanetSnapshot = false;
        return;
    }

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale) {
        // Discard any pre-warp walking shift targeting a superseded surface buffer; returning to SurfaceVoxels
        // rebuilds the entire 4-domain surface directly from the evolved authoritative GPU planet (#87).
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
    } else if (!persistence.replayState.isActive &&
               (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
                std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6)) {
        const double shiftEast = worldState.pendingGpuShiftEastMeters;
        const double shiftNorth = worldState.pendingGpuShiftNorthMeters;

        // Only stall for a blocking planet sync when Domain 3 actually shifts a column (every 64 m)
        // or after a macro time-warp, avoiding per-4 m GPU pipeline stalls during smooth walking/flight (#87).
        const double domain3SpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
        const bool willShiftDomain3 =
            (std::abs(resources.domainShiftRemainderEastMeters[3] + shiftEast) >= 0.5 * domain3SpacingMeters) ||
            (std::abs(resources.domainShiftRemainderNorthMeters[3] + shiftNorth) >= 0.5 * domain3SpacingMeters);
        const bool hasUnsubmittedOnThisBuffer = (commandBuffer == resources.activeRecordingCommandBuffer);
        const auto readablePlanetClock = hasUnsubmittedOnThisBuffer
            ? derivean::simulation::time::resolveSynchronizedSimulationClock(
                  resources.preRecordPlanetClock, resources.preRecordPlanetElapsedSeconds
              )
            : derivean::simulation::time::resolveSynchronizedSimulationClock(
                  resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
              );
        const auto synchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
        );
        const std::uint64_t readablePlanetSteps = hasUnsubmittedOnThisBuffer
            ? resources.preRecordPlanetStepCount
            : resources.gpuPlanetCommittedStepCount;
        const bool planetSyncStale =
            std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
                readablePlanetClock, synchronizedPlanetClock
            )) > 1.0e-9 ||
            worldState.currentPlanetState.completedStepCount != readablePlanetSteps;
        if (willShiftDomain3 && planetSyncStale) {
            simulation::syncCurrentPlanetStateBlocking(resources, worldState, commandBuffer);
        }

        const std::uint64_t shiftSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch shiftSpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor, shiftSnapshotEpoch, persistence.recordedPlanetCellSnapshots
            );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
                derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                    worldState.currentPlanetState.primaryFluidMaterial
                )
            )),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        const SurfaceAnchorInteriorColumn hostInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
        if (!preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, worldState.surfaceAnchor)) {
            std::fprintf(
                stderr,
                "[render] Failed to evolve overlapping persistent modified site before live surface shift.\n"
            );
        }
        const engine::gpu::GpuCrustReliefParams shiftCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
        const double fallbackFloorTemperatureKelvin =
            worldState.planetConfiguration.enableRadiativeCoolingToSpace
                ? std::min(
                      worldState.planetConfiguration.minimumTemperatureKelvin,
                      worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                  )
                : worldState.planetConfiguration.minimumTemperatureKelvin;
        if (dispatchSurfaceShift(
                commandBuffer,
                resources,
                shiftEast,
                shiftNorth,
                fallbackState,
                anchorSample.specificEnthalpyEquivalentKelvin,
                anchorSample.fluidDepthMeters,
                &shiftSpatialPatch,
                &shiftCrustRelief,
                &hostInteriorColumn,
                fallbackFloorTemperatureKelvin
            )) {
            if (!compositePersistentModifiedSitesOnCommandBuffer(
                    commandBuffer, resources, persistence, worldState, worldState.surfaceAnchor, false
                )) {
                std::fprintf(
                    stderr,
                    "[render] Persistent modified site composite failed after live surface shift; site remains pending.\n"
                );
            }
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            recordActiveRegionShift(
                persistence,
                worldState.surfaceAnchor,
                shiftEast,
                shiftNorth,
                fallbackState,
                anchorSample.specificEnthalpyEquivalentKelvin,
                anchorSample.fluidDepthMeters,
                hostInteriorColumn,
                true,
                shiftSnapshotEpoch,
                worldState.currentPlanetState.primaryFluidMaterial,
                shiftSpatialPatch.hasSpatialSamples,
                resources.domainShiftRemainderEastMeters,
                resources.domainShiftRemainderNorthMeters
            );
        } else {
            std::fprintf(
                stderr,
                "[render] Live GPU surface shift or interior column upload failed; preserving pending shift for retry.\n"
            );
        }
    }

    // When a live GPU surface shift fails and remains pending, active GPU surface cells still belong to
    // persistence.activeRegionHistory.currentAnchor rather than the newly advanced worldState.surfaceAnchor.
    // Keep local physics on that committed anchor and suppress SurfaceProbe dispatch/readback until retry
    // succeeds so old GPU cells are never stamped with the new anchor generation (#111 P2).
    const bool hasUnsyncedLiveSurfaceShift =
        !activeSurfaceStale &&
        !persistence.replayState.isActive &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const engine::voxel::SurfaceAnchor& committedSurfaceAnchor =
        hasUnsyncedLiveSurfaceShift ? persistence.activeRegionHistory.currentAnchor : worldState.surfaceAnchor;

    auto& frameSnapshot = persistence.pendingFrameSubmissionSnapshot;
    if (!activeSurfaceStale && completePendingArrivalProbeIfReady(resources, persistence, worldState) &&
        frameSnapshot.isValid && frameSnapshot.commandBuffer == commandBuffer) {
        // The arrival probe commits independently of the open frame. Keep the landing and its
        // warp cancellation together if the open frame rolls back.
        frameSnapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
        frameSnapshot.worldActiveViewMode = worldState.activeViewMode;
        frameSnapshot.worldPendingOrbitalWarpSeconds = worldState.pendingOrbitalWarpSeconds;
        frameSnapshot.worldPendingContinuousOrbitalWarpSeconds = worldState.pendingContinuousOrbitalWarpSeconds;
        frameSnapshot.worldIsPendingOrbitalWarpGeological = worldState.isPendingOrbitalWarpGeological;
    }

    bool forcePlanetDiagnosticsReadback = requestPlanetDiagnosticsReadback;
    if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
        const double jumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
        worldState.pendingRadiativeTimeJumpSeconds = 0.0;
        dispatchRadiativeTimeJumpOnResources(commandBuffer, resources, persistence, worldState, jumpSeconds);
        forcePlanetDiagnosticsReadback = true;
    }

    const bool hasUninitializedSurfaceReset =
        worldState.requiresGpuSurfaceReset &&
        resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration;
    const bool activeSurfaceReady = !activeSurfaceStale && !hasUninitializedSurfaceReset;

    if (stepDeltaSeconds > 0.0) {
        const auto currentWorldClock = engine::world::resolveWorldSimulationClock(worldState);
        const auto stepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
            derivean::simulation::time::advanceSimulationClock(currentWorldClock, -stepDeltaSeconds)
        );
        const double stepStartSeconds = derivean::simulation::time::toTotalSeconds(stepStartClock);
        const CommittedSimulationEvent committedStepEvent = appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            CommittedSimulationEvent{stepStartSeconds, stepDeltaSeconds, false, stepStartClock}
        );
        if (persistence.committedSimulationEvents.eventRuns.size() >
            persistence.committedSimulationEvents.maximumRetainedEventRuns) {
            compactCommittedSimulationEventLedger(persistence);
        }
        dispatchPlanetContinuumStep(
            commandBuffer,
            resources,
            worldState,
            stepStartClock,
            stepDeltaSeconds
        );
        if (activeSurfaceReady && !persistence.replayState.isActive) {
            dispatchSurfacePhysicsSubsteps(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                committedStepEvent.startElapsedSeconds,
                committedStepEvent.deltaSeconds
            );
            // Apply live surface radiative + interior geothermal exchange synchronously inside each step with 48-bit
            // double-single precision (#84, #86, #93) — zero deferred 2-second batch shifting pre-jump heating.
            dispatchSurfaceRadiativeCoolingPassWithClock(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                committedStepEvent.startElapsedClock,
                committedStepEvent.deltaSeconds
            );
        }
    }

    if (!activeSurfaceStale && persistence.replayState.isActive) {
        const bool isPausedReplayFrame = worldState.isSimulationPaused && (stepDeltaSeconds <= 0.0);
        advanceReplayBudgetOnCommandBuffer(
            commandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame,
            isPausedReplayFrame
        );
    }

    const std::uint32_t probeSlot = resources.nextProbeBufferIndex;
    const bool shouldDispatchProbe =
        activeSurfaceReady &&
        !persistence.replayState.isActive &&
        !hasUnsyncedLiveSurfaceShift &&
        resources.probeOutputBuffer != nullptr &&
        resources.probeDownloadBuffers[probeSlot] != nullptr;
    const bool probeDispatched = shouldDispatchProbe &&
        dispatchSurfaceRaymarchProbe(commandBuffer, resources, worldState, cameraRayOriginMeters, cameraRayDirectionUnit);
    if (probeDispatched) {
        // Non-dropping 4-slot probe ring: if the next slot is still in flight (>3 frames behind),
        // wait and retire/publish it via the shared generation-checked helper before reusing its buffer (#110 P1).
        if (resources.probeFences[probeSlot] != nullptr) {
            harvestCompletedProbeSlots(resources, worldState, true, probeSlot);
        }
    }

    resources.lastDispatchedIncludedProbe = false;
    resources.lastDispatchedIncludedPlanetSnapshot = false;
    const bool wantsPlanetReadback = forcePlanetDiagnosticsReadback || resources.deferredPlanetReadbackRequested;
    const bool canCopyPlanetSnapshot =
        wantsPlanetReadback &&
        (resources.pendingPlanetReadbackFence == nullptr) &&
        (resources.planetCellCount > 0U) &&
        (resources.planetCellStateBuffers[resources.activePlanetBufferIndex] != nullptr) &&
        (resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex] != nullptr) &&
        (resources.planetDownloadBuffer != nullptr) &&
        (resources.planetMantleLayerDownloadBuffer != nullptr);
    if (wantsPlanetReadback && !canCopyPlanetSnapshot && forcePlanetDiagnosticsReadback) {
        resources.deferredPlanetReadbackRequested = true;
    }

    if (probeDispatched || canCopyPlanetSnapshot) {
        SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (readbackCopyPass != nullptr) {
            if (probeDispatched) {
                SDL_GPUBufferRegion probeSource{
                    resources.probeOutputBuffer,
                    0U,
                    static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
                };
                SDL_GPUTransferBufferLocation probeDestination{resources.probeDownloadBuffers[probeSlot], 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);
                resources.probeSlotMeta[probeSlot] = ProbeSlotDispatchMetadata{
                    worldState.surfaceAnchorGeneration,
                    cameraRayOriginMeters,
                    cameraRayDirectionUnit,
                    static_cast<float>(resources.domainShiftRemainderEastMeters[3U]),
                    static_cast<float>(resources.domainShiftRemainderNorthMeters[3U]),
                };
                resources.lastDispatchedProbeSlot = probeSlot;
                resources.lastDispatchedIncludedProbe = true;
                resources.nextProbeBufferIndex =
                    static_cast<std::uint32_t>((probeSlot + 1U) % GpuSimulationResources::kProbeRingSlotCount);
            }
            if (canCopyPlanetSnapshot) {
                const std::uint32_t planetBytes =
                    resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
                const std::uint32_t mantleLayerBytes =
                    resources.planetCellCount *
                    static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
                SDL_GPUBufferRegion planetSource{
                    resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetBytes
                };
                SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
                SDL_GPUBufferRegion mantleLayerSource{
                    resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleLayerBytes
                };
                SDL_GPUTransferBufferLocation mantleLayerDestination{resources.planetMantleLayerDownloadBuffer, 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &mantleLayerSource, &mantleLayerDestination);
                resources.lastDispatchedIncludedPlanetSnapshot = true;
                resources.deferredPlanetReadbackRequested = false;
                resources.recordedPlanetReadback = {
                    resources.gpuPlanetCommittedClock,
                    resources.gpuPlanetCommittedStepCount,
                    resources.planetContinuumStepDurationSeconds,
                    resources.nextPlanetReadbackGeneration++,
                };
            }
            SDL_EndGPUCopyPass(readbackCopyPass);
        } else if (canCopyPlanetSnapshot) {
            resources.deferredPlanetReadbackRequested = true;
        }
    }
}

void GpuSimulationEngine::dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    simulation::dispatchFrameSimulation(
        commandBuffer,
        resources_,
        persistence_,
        worldState,
        stepDeltaSeconds,
        cameraRayOriginMeters,
        cameraRayDirectionUnit,
        requestPlanetDiagnosticsReadback
    );
}

namespace {

void trackSubmittedFenceInternal(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept {
    resources.activeRecordingCommandBuffer = nullptr;
    resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.protectedPreRecordSurfaceBufferIndex = GpuSimulationResources::kSurfaceBufferSlotCount;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex =
        GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
        GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
    persistence.pendingAsyncCacheCapture.harvestedSliceThisFrame = false;
    resolveProbeHorizonSeamSubmission(
        resources, persistence.pendingFrameSubmissionSnapshot.commandBuffer, submittedFence != nullptr
    );
    if (submittedFence == nullptr) {
        resources.lastDispatchedIncludedProbe = false;
        resources.lastDispatchedIncludedPlanetSnapshot = false;
        engine::world::SimulationWorldState* rollbackWorldState =
            (worldState != nullptr) ? worldState : persistence.pendingFrameSubmissionSnapshot.worldState;
        rollbackPendingReplaySubmission(resources, persistence, rollbackWorldState);
        rollbackPendingFrameSubmission(resources, persistence, rollbackWorldState);
        retireCompletedSubmissionFences(resources, false);
        return;
    }
    commitPendingReplaySubmission(persistence);
    commitPendingFrameSubmission(persistence);
    harvestCompletedReplayTimingSubmissions(resources, persistence, replayTimingObserver, false);
    bool fenceOwned = false;
    if (resources.gpuDevice != nullptr && persistence.replayState.lastDispatchedPhysicsEventCount > 0U) {
        const std::uint32_t dispatchedPhysicsEvents = persistence.replayState.lastDispatchedPhysicsEventCount;
        const std::uint64_t dispatchStartNanoseconds = persistence.replayState.lastDispatchedSteadyClockNanoseconds;
        persistence.replayState.lastDispatchedPhysicsEventCount = 0U;
        persistence.replayState.lastDispatchedSteadyClockNanoseconds = 0ULL;
        // Only track GPU physics timing when the fence is still unsignaled upon registration so the
        // observer brackets the actual false->true completion transition. An already-signaled fence
        // (e.g., after a blocking swapchain Present in SDL3 D3D12_Submit or a caller wait before
        // trackSubmittedFence) has an unknown completion instant and includes host wait time (#130).
        if (replayTimingObserver != nullptr && !SDL_QueryGPUFence(resources.gpuDevice, submittedFence)) {
            if (replayTimingObserver->registerSubmissionFence(submittedFence)) {
                resources.pendingReplayTimingSubmissions.push_back(PendingReplayTimingSubmission{
                    submittedFence,
                    dispatchedPhysicsEvents,
                    dispatchStartNanoseconds,
                });
                fenceOwned = true;
            }
        }
    }
    if (resources.lastDispatchedIncludedProbe) {
        const std::uint32_t slot = resources.lastDispatchedProbeSlot;
        SDL_GPUFence* supersededProbeFence = resources.probeFences[slot];
        resources.probeFences[slot] = submittedFence;
        resources.probeSequences[slot] = resources.nextProbeSequence++;
        fenceOwned = true;
        if (supersededProbeFence != nullptr &&
            supersededProbeFence != resources.pendingPlanetReadbackFence &&
            !isFenceReferencedByProbeRing(resources, supersededProbeFence) &&
            !isFenceReferencedByReplayTiming(resources, supersededProbeFence)) {
            enqueueOrReleaseRetiredSubmissionFence(resources, supersededProbeFence);
        }
    }
    resources.lastDispatchedIncludedProbe = false;

    // Arm pendingPlanetReadbackFence strictly when dispatchFrameSimulation actually encoded both
    // planet+mantle downloads onto this command buffer; ignore the caller hint so skipped-copy frames
    // cannot arm a phantom fence with stale generation/clock metadata (#142).
    (void)includedPlanetDiagnosticsCopy;
    if (resources.lastDispatchedIncludedPlanetSnapshot && resources.pendingPlanetReadbackFence == nullptr) {
        resources.pendingPlanetReadbackFence = submittedFence;
        resources.pendingPlanetReadback = resources.recordedPlanetReadback;
        fenceOwned = true;
    }
    resources.lastDispatchedIncludedPlanetSnapshot = false;

    retireCompletedSubmissionFences(resources, false);
    if (!fenceOwned) {
        enqueueOrReleaseRetiredSubmissionFence(resources, submittedFence);
    }
}

} // namespace

void trackSubmittedFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept {
    trackSubmittedFenceInternal(
        resources,
        persistence,
        nullptr,
        submittedFence,
        includedPlanetDiagnosticsCopy,
        worldState
    );
}

void GpuSimulationEngine::trackSubmittedFence(
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept {
    trackSubmittedFenceInternal(
        resources_,
        persistence_,
        &replayTimingObserver_,
        submittedFence,
        includedPlanetDiagnosticsCopy,
        worldState
    );
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    harvestCompletedReplayTimingSubmissions(resources_, persistence_, &replayTimingObserver_, waitForCompletion);
    retireCompletedSubmissionFences(resources_, waitForCompletion);
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, waitForCompletion);

    // Harvest every completed slot in the 4-slot probe ring via the shared generation-checked helper (#110 P1).
    harvestCompletedProbeSlots(resources_, worldState, waitForCompletion);
    if (worldState.pendingCrosshairTeleport) {
        engine::player::completePendingCrosshairTeleport(worldState);
    }

    // Harvest completed async planet+mantle readback atomically (cells + mantle + epoch + diagnostics + generation, #142).
    harvestCompletedPlanetReadback(resources_, worldState, waitForCompletion);
}

} // namespace derivean::render::simulation
