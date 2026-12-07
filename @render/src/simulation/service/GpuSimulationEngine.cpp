// Cohesive RAII facade coordinating GPU planet/surface steps, canonical macro-step jumps, rate-independent orbital time-warp, 4-slot probe ring, D3-gated epoch-synced readbacks, and completion-gated fence retirement (1215 lines).
#include "simulation/service/GpuSimulationEngine.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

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
    ReplayFenceTimingObserver& replayTimingObserver,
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
        bool isCompleted = replayTimingObserver.tryConsumeCompletionNanoseconds(
            entry.submissionFence,
            waitForCompletion,
            completionNanoseconds
        );
        if (!isCompleted && waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &entry.submissionFence, 1U);
            completionNanoseconds = currentSteadyClockNanosecondsNow();
            waitedOnSubmissionFence = true;
            isCompleted = true;
        }
        if (!isCompleted) {
            pendingSubmissions[writeIndex++] = entry;
            continue;
        }
        if (entry.physicsEventCount > 0U && completionNanoseconds > entry.dispatchStartSteadyClockNanoseconds) {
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

// Commits any pending GPU planet/surface resets onto `commandBuffer` before recording jumps, orbital warp,
// or live steps so same-frame Reset + Jump input preserves exact causal ordering (#91).
void applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }

    if (worldState.requiresGpuPlanetReset) {
        if (resources.pendingPlanetReadbackFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
            if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence) &&
                !isFenceReferencedByReplayTiming(resources, resources.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
            }
            resources.pendingPlanetReadbackFence = nullptr;
            resources.pendingPlanetReadbackGeneration = 0ULL;
        }
        resources.publishedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
        // Guarantee planet reset and any subsequent surface reset consume the exact same initial epoch (#75).
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.lastSyncedPlanetTimeSeconds = worldState.initialPlanetState.elapsedTimeSeconds;

        const auto resetPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        const auto resetMantleLayerStates =
            engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
        beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice, commandBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetUploadStagingBuffer,
            resetPlanetStates.data(),
            static_cast<std::uint32_t>(resetPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState))
        );
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice, commandBuffer,
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerUploadStagingBuffer,
            resetMantleLayerStates.data(),
            static_cast<std::uint32_t>(resetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState))
        );
        resources.gpuPlanetCommittedElapsedSeconds = worldState.initialPlanetState.elapsedTimeSeconds;
        resources.gpuPlanetCommittedStepCount = worldState.initialPlanetState.completedStepCount;
        const SurfaceAnchorInteriorColumn resetInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
        uploadSurfaceAnchorInteriorWithinCommandBuffer(commandBuffer, resources, resetInteriorColumn);
        resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
        worldState.requiresGpuPlanetReset = false;
    }

    if (worldState.requiresGpuSurfaceReset) {
        const bool domainsAlreadyInitializedForGeneration =
            (resources.surfaceResetDomainsInitializedAnchorGeneration == worldState.surfaceAnchorGeneration);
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
                return;
            }
            resources.domainShiftRemainderEastMeters.fill(0.0);
            resources.domainShiftRemainderNorthMeters.fill(0.0);
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            resetSurfaceRegionPersistence(persistence, worldState, false, &resources);
            resources.surfaceResetDomainsInitializedAnchorGeneration = worldState.surfaceAnchorGeneration;
        }
        // Defer publishing reset grounding and height until an authoritative GPU readback succeeds for the
        // new anchor generation (#112 P2).
        if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
            worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            worldState.playerLocomotion.isGrounded = false;
            return;
        }
        applyAuthoritativeSurfaceResetGrounding(resources, worldState);
    }
}

void capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds = 0.0
) noexcept {
    if (commandBuffer == nullptr) {
        return;
    }
    auto& snapshot = persistence.pendingFrameSubmissionSnapshot;
    if (snapshot.isValid && snapshot.commandBuffer == commandBuffer) {
        return;
    }

    double preRecordElapsedSimulationSeconds = worldState.elapsedSimulationSeconds;
    std::uint64_t preRecordCompletedSimulationSteps = worldState.completedSimulationSteps;
    if (preAppliedStepDeltaSeconds > 0.0) {
        const double reconstructedElapsedSimulationSeconds =
            std::max(0.0, worldState.elapsedSimulationSeconds - preAppliedStepDeltaSeconds);
        const std::uint64_t reconstructedCompletedSimulationSteps =
            (worldState.completedSimulationSteps > 0ULL) ? (worldState.completedSimulationSteps - 1ULL) : 0ULL;
        const double clockMatchToleranceSeconds =
            std::max(1.0e-12, std::abs(reconstructedElapsedSimulationSeconds) * 1.0e-12);
        if (resources.gpuPlanetCommittedStepCount == reconstructedCompletedSimulationSteps &&
            std::abs(resources.gpuPlanetCommittedElapsedSeconds - reconstructedElapsedSimulationSeconds) <=
                clockMatchToleranceSeconds) {
            preRecordElapsedSimulationSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        } else {
            preRecordElapsedSimulationSeconds = reconstructedElapsedSimulationSeconds;
        }
        preRecordCompletedSimulationSteps = reconstructedCompletedSimulationSteps;
    }

    snapshot.isValid = true;
    snapshot.commandBuffer = commandBuffer;
    snapshot.worldState = &worldState;
    snapshot.worldElapsedSimulationSeconds = preRecordElapsedSimulationSeconds;
    snapshot.worldCompletedSimulationSteps = preRecordCompletedSimulationSteps;
    snapshot.worldMicroStepAccumulatorSeconds = worldState.microStepAccumulatorSeconds;
    snapshot.worldPendingSingleStepCount = worldState.pendingSingleStepCount;
    snapshot.worldPendingOrbitalWarpSeconds = worldState.pendingOrbitalWarpSeconds;
    snapshot.worldIsPendingOrbitalWarpGeological = worldState.isPendingOrbitalWarpGeological;
    snapshot.worldOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    snapshot.worldPendingRadiativeTimeJumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
    snapshot.worldPendingGpuShiftEastMeters = worldState.pendingGpuShiftEastMeters;
    snapshot.worldPendingGpuShiftNorthMeters = worldState.pendingGpuShiftNorthMeters;
    snapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
    snapshot.worldActiveViewMode = worldState.activeViewMode;
    snapshot.committedSimulationEventCount = persistence.committedSimulationEvents.size();
    snapshot.activePlanetBufferIndex = resources.activePlanetBufferIndex;
    snapshot.gpuPlanetCommittedElapsedSeconds = resources.gpuPlanetCommittedElapsedSeconds;
    snapshot.gpuPlanetCommittedStepCount = resources.gpuPlanetCommittedStepCount;
    snapshot.lastPlanetStepDeltaSeconds = resources.lastPlanetStepDeltaSeconds;
    snapshot.deferredPlanetReadbackRequested = resources.deferredPlanetReadbackRequested;
    snapshot.nextPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration;
    snapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    snapshot.domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
    snapshot.domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
    snapshot.nextProbeBufferIndex = resources.nextProbeBufferIndex;
    snapshot.deferReplayWorkThisFrame = persistence.replayState.deferReplayWorkThisFrame;
    snapshot.activeRegionAppliedShiftCount = persistence.activeRegionHistory.appliedShifts.size();
    snapshot.activeRegionCurrentAnchor = persistence.activeRegionHistory.currentAnchor;
}

void commitPendingFrameSubmission(SurfaceRegionPersistenceState& persistence) noexcept {
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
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
        targetWorldState->elapsedSimulationSeconds = snapshot.worldElapsedSimulationSeconds;
        targetWorldState->completedSimulationSteps = snapshot.worldCompletedSimulationSteps;
        targetWorldState->microStepAccumulatorSeconds = snapshot.worldMicroStepAccumulatorSeconds;
        targetWorldState->pendingSingleStepCount = snapshot.worldPendingSingleStepCount;
        targetWorldState->pendingOrbitalWarpSeconds = snapshot.worldPendingOrbitalWarpSeconds;
        targetWorldState->isPendingOrbitalWarpGeological = snapshot.worldIsPendingOrbitalWarpGeological;
        targetWorldState->orbitalMacroEpoch = snapshot.worldOrbitalMacroEpoch;
        targetWorldState->pendingRadiativeTimeJumpSeconds = snapshot.worldPendingRadiativeTimeJumpSeconds;
        targetWorldState->pendingGpuShiftEastMeters = snapshot.worldPendingGpuShiftEastMeters;
        targetWorldState->pendingGpuShiftNorthMeters = snapshot.worldPendingGpuShiftNorthMeters;
        targetWorldState->pendingSurfaceTransition = snapshot.worldPendingSurfaceTransition;
        targetWorldState->activeViewMode = snapshot.worldActiveViewMode;
    }
    if (persistence.committedSimulationEvents.size() > snapshot.committedSimulationEventCount) {
        persistence.committedSimulationEvents.resize(snapshot.committedSimulationEventCount);
    }
    resources.activePlanetBufferIndex = snapshot.activePlanetBufferIndex;
    resources.gpuPlanetCommittedElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.gpuPlanetCommittedStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.preRecordPlanetElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.preRecordPlanetStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.lastPlanetStepDeltaSeconds = snapshot.lastPlanetStepDeltaSeconds;
    resources.deferredPlanetReadbackRequested = snapshot.deferredPlanetReadbackRequested;
    resources.nextPlanetReadbackGeneration =
        std::max(snapshot.nextPlanetReadbackGeneration, resources.publishedPlanetReadbackGeneration + 1ULL);
    resources.activeSurfaceBufferIndex = snapshot.activeSurfaceBufferIndex;
    resources.domainShiftRemainderEastMeters = snapshot.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = snapshot.domainShiftRemainderNorthMeters;
    resources.nextProbeBufferIndex = snapshot.nextProbeBufferIndex;
    persistence.replayState.deferReplayWorkThisFrame = snapshot.deferReplayWorkThisFrame;
    if (persistence.activeRegionHistory.appliedShifts.size() > snapshot.activeRegionAppliedShiftCount) {
        persistence.activeRegionHistory.appliedShifts.resize(snapshot.activeRegionAppliedShiftCount);
    }
    persistence.activeRegionHistory.currentAnchor = snapshot.activeRegionCurrentAnchor;
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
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
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState);
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);

    const bool hasUnsyncedLiveSurfaceShift =
        (worldState.orbitalMacroEpoch == persistence.activeSurfaceBufferMacroEpoch) &&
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
        const double stepSeconds =
            derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
                orbitConfiguration, worldState.elapsedSimulationSeconds, remainingSeconds
            );
        if (!std::isfinite(stepSeconds) || stepSeconds <= 0.0) {
            break;
        }
        const double stepStartSeconds = worldState.elapsedSimulationSeconds;
        worldState.elapsedSimulationSeconds += stepSeconds;
        worldState.completedSimulationSteps += 1ULL;
        persistence.committedSimulationEvents.push_back(CommittedSimulationEvent{stepStartSeconds, stepSeconds, true});

        dispatchPlanetRadiativeCoolingPass(commandBuffer, resources, worldState, stepStartSeconds, stepSeconds);
        const bool hasUninitializedSurfaceReset =
            worldState.requiresGpuSurfaceReset &&
            resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration;
        if (!persistence.replayState.isActive && !hasUninitializedSurfaceReset) {
            dispatchSurfaceRadiativeCoolingPass(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                stepStartSeconds,
                stepSeconds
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
    resources_.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    resources_.activeRecordingCommandBuffer = nullptr;
    resources_.preRecordPlanetElapsedSeconds = worldState.elapsedSimulationSeconds;
    resources_.preRecordPlanetStepCount = worldState.completedSimulationSteps;
    resources_.gpuPlanetCommittedElapsedSeconds = worldState.elapsedSimulationSeconds;
    resources_.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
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
    harvestCompletedReplayTimingSubmissions(resources_, persistence_, replayTimingObserver_, false);
    simulation::preparePendingSurfaceTransition(resources_, persistence_, worldState);
}

void GpuSimulationEngine::beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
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

    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    const double addedContinuousWarpSeconds =
        (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0)
            ? (worldState.orbitalWarpRateSecondsPerRealSecond * std::clamp(frameDeltaSeconds, 0.0, 0.1))
            : 0.0;

    const double candidatePendingOrbitalWarpSeconds =
        worldState.pendingOrbitalWarpSeconds + addedContinuousWarpSeconds;
    if (candidatePendingOrbitalWarpSeconds <= 1.0e-9) {
        return 0U;
    }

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
        derivean::simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
            orbitConfig,
            worldState.elapsedSimulationSeconds,
            candidatePendingOrbitalWarpSeconds,
            worldState.orbitalWarpRateSecondsPerRealSecond,
            candidateIsPendingOrbitalWarpGeological
        );
    if (!std::isfinite(firstStepSeconds) || firstStepSeconds <= 0.0) {
        if (addedContinuousWarpSeconds > 0.0) {
            capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
            worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
            worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;
        }
        return 0U;
    }

    // Commit any pending reset and capture pre-warp host clock/scheduler/epoch state before encoding
    // orbital warp passes so a failed or cancelled submission rolls back atomically (#91, #107).
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources_, persistence_, worldState);
    worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
    worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;

    std::uint32_t executedSteps = 0U;
    double stepSeconds = firstStepSeconds;
    while (executedSteps < maxMacroStepsPerFrame && std::isfinite(stepSeconds) && stepSeconds > 0.0) {
        const double remainderSnapEpsilon =
            (stepSeconds >= 1.0) ? std::max(1.0e-6, stepSeconds * 1.0e-12) : 1.0e-9;
        const double stepStartSeconds = worldState.elapsedSimulationSeconds;
        worldState.elapsedSimulationSeconds += stepSeconds;
        worldState.completedSimulationSteps += 1ULL;
        const double remainingPendingSeconds = worldState.pendingOrbitalWarpSeconds - stepSeconds;
        if (remainingPendingSeconds <= remainderSnapEpsilon) {
            worldState.pendingOrbitalWarpSeconds = 0.0;
            worldState.isPendingOrbitalWarpGeological = false;
        } else {
            worldState.pendingOrbitalWarpSeconds = remainingPendingSeconds;
        }

        dispatchPlanetRadiativeCoolingPass(commandBuffer, resources_, worldState, stepStartSeconds, stepSeconds);
        ++executedSteps;

        if (executedSteps >= maxMacroStepsPerFrame || worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
            break;
        }
        stepSeconds = derivean::simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
            orbitConfig,
            worldState.elapsedSimulationSeconds,
            worldState.pendingOrbitalWarpSeconds,
            worldState.orbitalWarpRateSecondsPerRealSecond,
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

std::size_t GpuSimulationEngine::retainedShiftHistoryBytes() const noexcept {
    return simulation::computeRetainedShiftHistoryBytes(persistence_);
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

    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState);
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState, stepDeltaSeconds);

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
        const double readablePlanetElapsed = hasUnsubmittedOnThisBuffer
            ? resources.preRecordPlanetElapsedSeconds
            : resources.gpuPlanetCommittedElapsedSeconds;
        const std::uint64_t readablePlanetSteps = hasUnsubmittedOnThisBuffer
            ? resources.preRecordPlanetStepCount
            : resources.gpuPlanetCommittedStepCount;
        const bool planetSyncStale =
            std::abs(readablePlanetElapsed - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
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
        const engine::gpu::GpuCrustReliefParams shiftCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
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
                &hostInteriorColumn
            )) {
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

    if (completePendingArrivalProbeIfReady(resources, persistence, worldState) &&
        persistence.pendingFrameSubmissionSnapshot.isValid &&
        persistence.pendingFrameSubmissionSnapshot.commandBuffer == commandBuffer) {
        // Arrival finalization executed and committed on its own blocking GPU probe submission;
        // preserve that committed landing view state if the open frame command buffer later rolls back (#107).
        persistence.pendingFrameSubmissionSnapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
        persistence.pendingFrameSubmissionSnapshot.worldActiveViewMode = worldState.activeViewMode;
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

    if (stepDeltaSeconds > 0.0) {
        const double stepStartSeconds = std::max(0.0, worldState.elapsedSimulationSeconds - stepDeltaSeconds);
        persistence.committedSimulationEvents.push_back(CommittedSimulationEvent{stepStartSeconds, stepDeltaSeconds, false});
        dispatchPlanetContinuumStep(commandBuffer, resources, worldState, stepStartSeconds, stepDeltaSeconds);
        if (!persistence.replayState.isActive && !hasUninitializedSurfaceReset) {
            dispatchSurfacePhysicsSubsteps(
                commandBuffer, resources, worldState, committedSurfaceAnchor, stepStartSeconds, stepDeltaSeconds
            );
            // Apply live surface radiative + interior geothermal exchange synchronously inside each step with 48-bit
            // double-single precision (#84, #86, #93) — zero deferred 2-second batch shifting pre-jump heating.
            if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
                worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
                dispatchSurfaceRadiativeCoolingPass(
                    commandBuffer,
                    resources,
                    worldState,
                    committedSurfaceAnchor,
                    stepStartSeconds,
                    stepDeltaSeconds
                );
            }
        }
    }

    if (persistence.replayState.isActive) {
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
        !persistence.replayState.isActive &&
        !hasUnsyncedLiveSurfaceShift &&
        !hasUninitializedSurfaceReset &&
        resources.probeOutputBuffer != nullptr &&
        resources.probeDownloadBuffers[probeSlot] != nullptr;
    if (shouldDispatchProbe) {
        dispatchSurfaceRaymarchProbe(commandBuffer, resources, worldState, cameraRayOriginMeters, cameraRayDirectionUnit);

        // Non-dropping 4-slot probe ring: if the next slot is still in flight (>3 frames behind),
        // wait and retire/publish it via the shared generation-checked helper before reusing its buffer (#110 P1).
        if (resources.probeFences[probeSlot] != nullptr) {
            harvestCompletedProbeSlots(resources, worldState, true, probeSlot);
        }
    }

    resources.lastDispatchedIncludedProbe = false;
    resources.lastDispatchedIncludedPlanetSnapshot = false;
    const bool wantsPlanetReadback = forcePlanetDiagnosticsReadback || resources.deferredPlanetReadbackRequested;
    const bool canCopyPlanetSnapshot = wantsPlanetReadback && (resources.pendingPlanetReadbackFence == nullptr);
    if (wantsPlanetReadback && !canCopyPlanetSnapshot && forcePlanetDiagnosticsReadback) {
        resources.deferredPlanetReadbackRequested = true;
    }

    if (shouldDispatchProbe || canCopyPlanetSnapshot) {
        SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (shouldDispatchProbe) {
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
            const std::uint32_t planetBytes = resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
            const std::uint32_t mantleLayerBytes =
                resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
            SDL_GPUBufferRegion planetSource{resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetBytes};
            SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
            SDL_GPUBufferRegion mantleLayerSource{resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleLayerBytes};
            SDL_GPUTransferBufferLocation mantleLayerDestination{resources.planetMantleLayerDownloadBuffer, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &mantleLayerSource, &mantleLayerDestination);
            resources.lastDispatchedIncludedPlanetSnapshot = true;
            resources.deferredPlanetReadbackRequested = false;
            resources.lastDispatchedPlanetReadbackElapsedSeconds = resources.gpuPlanetCommittedElapsedSeconds;
            resources.lastDispatchedPlanetReadbackStepCount = resources.gpuPlanetCommittedStepCount;
            resources.lastDispatchedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
        }
        SDL_EndGPUCopyPass(readbackCopyPass);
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

void GpuSimulationEngine::trackSubmittedFence(
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept {
    resources_.activeRecordingCommandBuffer = nullptr;
    persistence_.pendingAsyncCacheCapture.harvestedSliceThisFrame = false;
    if (submittedFence == nullptr) {
        resources_.lastDispatchedIncludedProbe = false;
        resources_.lastDispatchedIncludedPlanetSnapshot = false;
        engine::world::SimulationWorldState* rollbackWorldState =
            (worldState != nullptr) ? worldState : persistence_.pendingFrameSubmissionSnapshot.worldState;
        rollbackPendingReplaySubmission(resources_, persistence_, rollbackWorldState);
        rollbackPendingFrameSubmission(resources_, persistence_, rollbackWorldState);
        retireCompletedSubmissionFences(resources_, false);
        return;
    }
    commitPendingReplaySubmission(persistence_);
    commitPendingFrameSubmission(persistence_);
    harvestCompletedReplayTimingSubmissions(resources_, persistence_, replayTimingObserver_, false);
    bool fenceOwned = false;
    if (resources_.gpuDevice != nullptr && persistence_.replayState.lastDispatchedPhysicsEventCount > 0U) {
        const std::uint32_t dispatchedPhysicsEvents = persistence_.replayState.lastDispatchedPhysicsEventCount;
        const std::uint64_t dispatchStartNanoseconds = persistence_.replayState.lastDispatchedSteadyClockNanoseconds;
        persistence_.replayState.lastDispatchedPhysicsEventCount = 0U;
        persistence_.replayState.lastDispatchedSteadyClockNanoseconds = 0ULL;
        if (SDL_QueryGPUFence(resources_.gpuDevice, submittedFence)) {
            const std::uint64_t completionNanoseconds = currentSteadyClockNanosecondsNow();
            if (completionNanoseconds > dispatchStartNanoseconds) {
                const double elapsedMilliseconds =
                    static_cast<double>(completionNanoseconds - dispatchStartNanoseconds) * 1.0e-6;
                recordCompletedReplayFrameDuration(persistence_, dispatchedPhysicsEvents, elapsedMilliseconds);
            }
        } else {
            resources_.pendingReplayTimingSubmissions.push_back(PendingReplayTimingSubmission{
                submittedFence,
                dispatchedPhysicsEvents,
                dispatchStartNanoseconds,
            });
            replayTimingObserver_.registerSubmissionFence(submittedFence);
            fenceOwned = true;
        }
    }
    if (resources_.lastDispatchedIncludedProbe) {
        const std::uint32_t slot = resources_.lastDispatchedProbeSlot;
        SDL_GPUFence* supersededProbeFence = resources_.probeFences[slot];
        resources_.probeFences[slot] = submittedFence;
        resources_.probeSequences[slot] = resources_.nextProbeSequence++;
        fenceOwned = true;
        if (supersededProbeFence != nullptr &&
            supersededProbeFence != resources_.pendingPlanetReadbackFence &&
            !isFenceReferencedByProbeRing(resources_, supersededProbeFence) &&
            !isFenceReferencedByReplayTiming(resources_, supersededProbeFence)) {
            enqueueOrReleaseRetiredSubmissionFence(resources_, supersededProbeFence);
        }
    }
    resources_.lastDispatchedIncludedProbe = false;

    const bool recordedPlanetCopy =
        resources_.lastDispatchedIncludedPlanetSnapshot ||
        (includedPlanetDiagnosticsCopy && resources_.pendingPlanetReadbackFence == nullptr);
    if (recordedPlanetCopy && resources_.pendingPlanetReadbackFence == nullptr) {
        resources_.pendingPlanetReadbackFence = submittedFence;
        resources_.pendingPlanetReadbackElapsedSeconds = resources_.lastDispatchedPlanetReadbackElapsedSeconds;
        resources_.pendingPlanetReadbackStepCount = resources_.lastDispatchedPlanetReadbackStepCount;
        resources_.pendingPlanetReadbackGeneration = resources_.lastDispatchedPlanetReadbackGeneration;
        fenceOwned = true;
    }
    resources_.lastDispatchedIncludedPlanetSnapshot = false;

    retireCompletedSubmissionFences(resources_, false);
    if (!fenceOwned) {
        enqueueOrReleaseRetiredSubmissionFence(resources_, submittedFence);
    }
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    harvestCompletedReplayTimingSubmissions(resources_, persistence_, replayTimingObserver_, waitForCompletion);
    retireCompletedSubmissionFences(resources_, waitForCompletion);
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, waitForCompletion);

    // Harvest every completed slot in the 4-slot probe ring via the shared generation-checked helper (#110 P1).
    harvestCompletedProbeSlots(resources_, worldState, waitForCompletion);
    if (worldState.pendingCrosshairTeleport) {
        engine::player::completePendingCrosshairTeleport(worldState);
    }

    if (resources_.pendingPlanetReadbackFence != nullptr) {
        // If a CPU world reset is already pending (#75), any in-flight or completed pre-reset GPU snapshot is
        // obsolete and must be retired without publishing stale bytes into the reset world state.
        if (worldState.requiresGpuPlanetReset) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            if (!isFenceReferencedByProbeRing(resources_, resources_.pendingPlanetReadbackFence) &&
                !isFenceReferencedByReplayTiming(resources_, resources_.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
            resources_.publishedPlanetReadbackGeneration = resources_.nextPlanetReadbackGeneration++;
            return;
        }

        bool planetReady = false;
        if (waitForCompletion) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            planetReady = true;
        } else {
            planetReady = SDL_QueryGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
        }

        if (planetReady) {
            if (resources_.pendingPlanetReadbackGeneration > resources_.publishedPlanetReadbackGeneration) {
                const std::uint32_t planetBytes =
                    resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
                const std::uint32_t mantleLayerBytes =
                    resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
                if (void* mappedPlanet = SDL_MapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer, false)) {
                    std::memcpy(resources_.planetReadbackScratch.data(), mappedPlanet, planetBytes);
                    SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer);
                    if (void* mappedMantleLayer = SDL_MapGPUTransferBuffer(
                            resources_.gpuDevice, resources_.planetMantleLayerDownloadBuffer, false)) {
                        std::memcpy(resources_.planetMantleLayerReadbackScratch.data(), mappedMantleLayer, mantleLayerBytes);
                        SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.planetMantleLayerDownloadBuffer);
                    }
                    applyPlanetSnapshotToWorldState(
                        resources_,
                        worldState,
                        resources_.planetReadbackScratch,
                        resources_.planetMantleLayerReadbackScratch,
                        resources_.pendingPlanetReadbackElapsedSeconds,
                        resources_.pendingPlanetReadbackStepCount
                    );
                    resources_.publishedPlanetReadbackGeneration = resources_.pendingPlanetReadbackGeneration;
                }
            }
            if (!isFenceReferencedByProbeRing(resources_, resources_.pendingPlanetReadbackFence) &&
                !isFenceReferencedByReplayTiming(resources_, resources_.pendingPlanetReadbackFence)) {
                if (!waitForCompletion) {
                    SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
                }
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
        }
    }
}

} // namespace derivean::render::simulation
