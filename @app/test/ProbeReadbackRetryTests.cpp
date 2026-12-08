// One shared GPU fixture covers probe ring mapping, origin publication, and recovery under slot pressure (326 lines).
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::application::test {
namespace {

bool verifyProbeReadbackRetry(
    render::simulation::GpuSimulationResources& resources,
    render::simulation::SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    namespace gpu = render::simulation;
    const auto recordProbe = [&](float eastMeters, bool requestPlanetDiagnostics) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-239] Acquiring a probe command buffer failed: %s\n", SDL_GetError());
            return commandBuffer;
        }
        gpu::dispatchFrameSimulation(
            commandBuffer, resources, persistence, worldState,
            0.0, {eastMeters, 1000.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, requestPlanetDiagnostics
        );
        return commandBuffer;
    };
    const auto submitRecordedProbe = [&](SDL_GPUCommandBuffer* commandBuffer, bool requestPlanetDiagnostics) {
        if (commandBuffer == nullptr) {
            return false;
        }
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        gpu::trackSubmittedFence(resources, persistence, submittedFence, requestPlanetDiagnostics, &worldState);
        if (submittedFence == nullptr) {
            std::fprintf(stderr, "[test-239] Probe submission failed: %s\n", SDL_GetError());
        }
        return submittedFence != nullptr;
    };
    const auto submitProbe = [&](float eastMeters, bool requestPlanetDiagnostics = false) {
        return submitRecordedProbe(recordProbe(eastMeters, requestPlanetDiagnostics), requestPlanetDiagnostics);
    };
    const auto publishedProbeMatches = [&](std::uint64_t sequence, float eastMeters) {
        const auto& probe = worldState.latestSurfaceProbeResult;
        return sequence != 0ULL && resources.publishedProbeSequence == sequence &&
            probe.hasCrosshairRaySample && probe.hasRayMetadata && probe.hitFoundFlag > 0.5f &&
            probe.probeAnchorGeneration == worldState.surfaceAnchorGeneration &&
            probe.hitEastMeters == eastMeters && probe.probeRayOriginX == eastMeters;
    };
    const auto countPendingProbes = [&]() {
        return static_cast<unsigned>(std::count_if(
            resources.probeFences.begin(), resources.probeFences.end(),
            [](const SDL_GPUFence* fence) { return fence != nullptr; }
        ));
    };

    const auto olderSlot = resources.nextProbeBufferIndex;
    if (!submitProbe(1.0f, true)) {
        return false;
    }
    const auto newerSlot = resources.nextProbeBufferIndex;
    if (!submitProbe(2.0f) || !SDL_WaitForGPUIdle(resources.gpuDevice) || countPendingProbes() != 2U) {
        std::fprintf(stderr, "[test-239] Expected two completed GPU probe copies.\n");
        return false;
    }
    const auto olderSequence = resources.probeSequences[olderSlot];
    const auto newerSequence = resources.probeSequences[newerSlot];
    SDL_GPUFence* sharedFence = resources.probeFences[olderSlot];
    SDL_GPUFence* newerFence = resources.probeFences[newerSlot];
    if (olderSequence == 0ULL || newerSequence <= olderSequence ||
        resources.pendingPlanetReadbackFence != sharedFence) {
        std::fprintf(stderr, "[test-239] Expected ordered probe copies and a shared planet fence.\n");
        return false;
    }

    // Keep the actual GPU bytes and fence intact while making the newest transfer unavailable to the mapper.
    SDL_GPUTransferBuffer* newerBuffer = std::exchange(resources.probeDownloadBuffers[newerSlot], nullptr);
    const bool publishedOlder = gpu::harvestCompletedProbeSlots(resources, worldState, false);
    resources.probeDownloadBuffers[newerSlot] = newerBuffer;
    const auto pendingAfterFault = countPendingProbes();
    const auto sequenceAfterFault = resources.publishedProbeSequence;
    const bool fallbackPassed = publishedOlder && publishedProbeMatches(olderSequence, 1.0f) &&
        pendingAfterFault == 1U && resources.probeFences[olderSlot] == nullptr &&
        resources.probeFences[newerSlot] == newerFence && resources.probeSequences[newerSlot] == newerSequence &&
        resources.pendingPlanetReadbackFence == sharedFence;
    const bool retryPassed = gpu::harvestCompletedProbeSlots(resources, worldState, true) &&
        publishedProbeMatches(newerSequence, 2.0f) && countPendingProbes() == 0U;
    const bool sharedFencePassed = gpu::harvestCompletedPlanetReadback(resources, worldState, true) &&
        resources.pendingPlanetReadbackFence == nullptr;
    std::printf(
        "[test-239] Mapping failure: fallback=%d sequence=%llu, pending=%u, retry=%d sequence=%llu, shared fence=%d\n",
        fallbackPassed, static_cast<unsigned long long>(sequenceAfterFault), pendingAfterFault,
        retryPassed, static_cast<unsigned long long>(resources.publishedProbeSequence), sharedFencePassed
    );
    if (!fallbackPassed || !retryPassed || !sharedFencePassed) {
        return false;
    }

    const auto unreadSlot = resources.nextProbeBufferIndex;
    if (!submitProbe(3.0f)) {
        return false;
    }
    const auto unreadSequence = resources.probeSequences[unreadSlot];
    const auto reusableSlot = resources.nextProbeBufferIndex;
    // Model a write cursor that has wrapped back to the unread slot while another slot is free.
    resources.nextProbeBufferIndex = unreadSlot;
    SDL_GPUTransferBuffer* unreadBuffer = std::exchange(resources.probeDownloadBuffers[unreadSlot], nullptr);
    const bool submittedAnotherProbe = submitProbe(4.0f);
    resources.probeDownloadBuffers[unreadSlot] = unreadBuffer;
    const bool reusedFreeSlot = submittedAnotherProbe && resources.lastDispatchedProbeSlot == reusableSlot &&
        resources.probeSequences[unreadSlot] == unreadSequence &&
        resources.probeSequences[reusableSlot] > unreadSequence && countPendingProbes() == 2U;
    const auto newestSequence = resources.probeSequences[reusableSlot];
    const bool supersededUnreadProbe = gpu::harvestCompletedProbeSlots(resources, worldState, true) &&
        publishedProbeMatches(newestSequence, 4.0f) && countPendingProbes() == 0U;
    std::printf(
        "[test-239] Wrapped cursor: used free slot=%d, newer result superseded unread slot=%d\n",
        reusedFreeSlot, supersededUnreadProbe
    );
    if (!reusedFreeSlot || !supersededUnreadProbe) {
        return false;
    }

    constexpr auto ringSlotCount = static_cast<std::uint32_t>(gpu::GpuSimulationResources::kProbeRingSlotCount);
    constexpr float firstEastMeters = 5.0f;
    const auto wrappedSlot = resources.nextProbeBufferIndex;
    const auto publishedBeforeWrap = resources.publishedProbeSequence;
    for (std::uint32_t frameIndex = 0; frameIndex < ringSlotCount; ++frameIndex) {
        if (!submitProbe(firstEastMeters + static_cast<float>(frameIndex), frameIndex == 0U)) {
            return false;
        }
    }
    SDL_GPUFence* wrappedSharedFence = resources.probeFences[wrappedSlot];
    if (!SDL_WaitForGPUIdle(resources.gpuDevice) || countPendingProbes() != ringSlotCount ||
        resources.nextProbeBufferIndex != wrappedSlot || wrappedSharedFence == nullptr ||
        resources.pendingPlanetReadbackFence != wrappedSharedFence ||
        resources.publishedProbeSequence != publishedBeforeWrap) {
        std::fprintf(stderr, "[test-300] Expected the submission cursor to wrap over a full completed ring.\n");
        return false;
    }

    const auto firstRecoverySequence = resources.nextProbeSequence;
    const float firstRecoveryEastMeters = firstEastMeters + static_cast<float>(ringSlotCount);
    const float secondRecoveryEastMeters = firstRecoveryEastMeters + 1.0f;
    SDL_GPUTransferBuffer* wrappedBuffer = std::exchange(resources.probeDownloadBuffers[wrappedSlot], nullptr);
    const bool submittedFirstRecovery = submitProbe(firstRecoveryEastMeters);
    const bool publishedLatestCompleted = publishedProbeMatches(firstRecoverySequence - 1ULL, firstRecoveryEastMeters - 1.0f);
    const bool queuedFirstRecovery = submittedFirstRecovery &&
        resources.lastDispatchedProbeSlot != wrappedSlot &&
        resources.nextProbeSequence == firstRecoverySequence + 1ULL;
    const bool submittedSecondRecovery = submitProbe(secondRecoveryEastMeters);
    const bool queuedSecondRecovery = submittedSecondRecovery &&
        resources.lastDispatchedProbeSlot != wrappedSlot &&
        resources.nextProbeSequence == firstRecoverySequence + 2ULL;
    const bool preservedSharedFence = resources.pendingPlanetReadbackFence == wrappedSharedFence;
    const bool publishedSecondRecovery = gpu::harvestCompletedProbeSlots(resources, worldState, true) &&
        publishedProbeMatches(firstRecoverySequence + 1ULL, secondRecoveryEastMeters) && countPendingProbes() == 0U;
    resources.probeDownloadBuffers[wrappedSlot] = wrappedBuffer;
    const bool publishedPlanetSnapshot = gpu::harvestCompletedPlanetReadback(resources, worldState, true) &&
        resources.pendingPlanetReadbackFence == nullptr;
    std::printf(
        "[test-300] Full-ring wrap: latest completed=%d, queued frames=%d/%d, newest published=%d, shared planet fence=%d\n",
        publishedLatestCompleted, queuedFirstRecovery, queuedSecondRecovery, publishedSecondRecovery,
        preservedSharedFence && publishedPlanetSnapshot
    );
    if (!(publishedLatestCompleted && queuedFirstRecovery && queuedSecondRecovery &&
          publishedSecondRecovery && preservedSharedFence && publishedPlanetSnapshot)) {
        return false;
    }

    constexpr float faultProbeEastMeters = 20.0f;
    const auto faultSlot = resources.nextProbeBufferIndex;
    if (!submitProbe(faultProbeEastMeters, true) || !SDL_WaitForGPUIdle(resources.gpuDevice) ||
        countPendingProbes() != 1U || resources.pendingPlanetReadbackFence != resources.probeFences[faultSlot]) {
        std::fprintf(stderr, "[test-301] Expected one unread probe with a shared planet fence.\n");
        return false;
    }
    const auto faultSequence = resources.probeSequences[faultSlot];
    const auto publishedBeforeFault = resources.publishedProbeSequence;
    const auto nextSequenceBeforeFault = resources.nextProbeSequence;
    const auto cameraPositionBeforeFault = worldState.cameraState.surfacePositionMeters;
    const auto fencesBeforeFault = resources.probeFences;
    const auto sequencesBeforeFault = resources.probeSequences;
    resources.nextProbeBufferIndex = faultSlot;
    // Force seam re-upload to fail after slot selection while keeping the unread GPU bytes intact.
    resources.probeHorizonSeamPatchCache = {};
    auto* seamUploadBuffer = std::exchange(resources.probeHorizonSeamPatchUploadBuffer, nullptr);
    const bool originPublishedDuringFault = gpu::publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
    resources.probeHorizonSeamPatchUploadBuffer = seamUploadBuffer;
    const bool unreadProbeRetained = resources.probeFences == fencesBeforeFault &&
        resources.probeSequences == sequencesBeforeFault;
    const bool faultStatePreserved = resources.nextProbeBufferIndex == faultSlot &&
        resources.publishedProbeSequence == publishedBeforeFault &&
        resources.nextProbeSequence == nextSequenceBeforeFault &&
        worldState.cameraState.surfacePositionMeters == cameraPositionBeforeFault;
    const bool recoveredFaultProbe = gpu::harvestCompletedProbeSlots(resources, worldState, true) &&
        publishedProbeMatches(faultSequence, faultProbeEastMeters);
    const bool recoveredFaultPlanet = resources.pendingPlanetReadbackFence == fencesBeforeFault[faultSlot] &&
        gpu::harvestCompletedPlanetReadback(resources, worldState, true);
    std::printf(
        "[test-301] Origin dispatch failure: published=%d, retained unread=%d, preserved state=%d, "
        "retry harvested=%d, shared planet fence=%d\n",
        originPublishedDuringFault, unreadProbeRetained, faultStatePreserved, recoveredFaultProbe, recoveredFaultPlanet
    );
    if (originPublishedDuringFault || !unreadProbeRetained || !faultStatePreserved ||
        !recoveredFaultProbe || !recoveredFaultPlanet) {
        return false;
    }

    const auto occupiedSlot = resources.nextProbeBufferIndex;
    if (!submitProbe(21.0f) || countPendingProbes() != 1U) {
        return false;
    }
    resources.nextProbeBufferIndex = occupiedSlot;
    const auto unavailableSlot = (occupiedSlot + 1U) % ringSlotCount;
    const auto expectedOriginSlot = (occupiedSlot + 2U) % ringSlotCount;
    const auto fencesBeforeOrigin = resources.probeFences;
    const auto sequencesBeforeOrigin = resources.probeSequences;
    const auto originSequence = resources.nextProbeSequence;
    auto* unavailableBuffer = std::exchange(resources.probeDownloadBuffers[unavailableSlot], nullptr);
    const bool originPublished = gpu::publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
    resources.probeDownloadBuffers[unavailableSlot] = unavailableBuffer;
    const auto& originResult = worldState.latestSurfaceProbeResult;
    const auto& camera = worldState.cameraState;
    const bool publishedLandingPatch = originPublished && originResult.patchValidFlag > 0.5f &&
        std::isfinite(originResult.playerFootSurfaceHeightMeters) && !originResult.hasCrosshairRaySample &&
        !originResult.hasRayMetadata && originResult.hitFoundFlag == 0.0f &&
        originResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration &&
        camera.surfacePositionMeters == glm::vec3(
            0.0f, originResult.playerFootSurfaceHeightMeters + camera.eyeHeightAboveSurfaceMeters, 0.0f
        ) &&
        resources.publishedProbeSequence == originSequence && resources.nextProbeSequence == originSequence + 1ULL;
    const bool usedWritableSlot = resources.nextProbeBufferIndex == (expectedOriginSlot + 1U) % ringSlotCount &&
        resources.probeFences == fencesBeforeOrigin && resources.probeSequences == sequencesBeforeOrigin;
    gpu::harvestCompletedProbeSlots(resources, worldState, true);
    const bool retiredSupersededProbe = countPendingProbes() == 0U &&
        resources.publishedProbeSequence == originSequence;
    std::printf(
        "[test-301] Origin publication: landing patch=%d, skipped occupied and unavailable slots=%d, "
        "retired superseded probe=%d\n",
        publishedLandingPatch, usedWritableSlot, retiredSupersededProbe
    );
    if (!publishedLandingPatch || !usedWritableSlot || !retiredSupersededProbe) {
        return false;
    }

    constexpr float pressureProbeEastMeters = 22.0f;
    for (std::uint32_t slot = 0U; slot + 1U < ringSlotCount; ++slot) {
        if (!submitProbe(pressureProbeEastMeters + static_cast<float>(slot))) {
            return false;
        }
    }
    const float newestEastMeters = pressureProbeEastMeters + static_cast<float>(ringSlotCount - 1U);
    SDL_GPUCommandBuffer* pendingCommandBuffer = recordProbe(newestEastMeters, false);
    if (pendingCommandBuffer == nullptr) {
        return false;
    }
    const auto reservedSlot = resources.lastDispatchedProbeSlot;
    const auto cursorBeforePressure = resources.nextProbeBufferIndex;
    const auto sequenceBeforePressure = resources.nextProbeSequence;
    const auto fencesBeforePressure = resources.probeFences;
    const auto sequencesBeforePressure = resources.probeSequences;
    const bool rejectedRecordedSlot = resources.lastDispatchedIncludedProbe &&
        resources.probeFences[reservedSlot] == nullptr && countPendingProbes() == ringSlotCount - 1U &&
        !gpu::publishAuthoritativeGpuOriginFootProbe(resources, worldState, true) &&
        resources.lastDispatchedIncludedProbe && resources.lastDispatchedProbeSlot == reservedSlot &&
        resources.nextProbeBufferIndex == cursorBeforePressure &&
        resources.nextProbeSequence == sequenceBeforePressure && resources.publishedProbeSequence == originSequence &&
        resources.probeFences == fencesBeforePressure && resources.probeSequences == sequencesBeforePressure;
    if (!submitRecordedProbe(pendingCommandBuffer, false)) {
        return false;
    }
    const auto fullRingFences = resources.probeFences;
    const auto fullRingSequences = resources.probeSequences;
    const bool rejectedFullRing = countPendingProbes() == ringSlotCount &&
        !gpu::publishAuthoritativeGpuOriginFootProbe(resources, worldState, true) &&
        resources.nextProbeBufferIndex == cursorBeforePressure &&
        resources.nextProbeSequence == sequenceBeforePressure + 1ULL &&
        resources.publishedProbeSequence == originSequence &&
        resources.probeFences == fullRingFences && resources.probeSequences == fullRingSequences;
    const bool recoveredFullRing = gpu::harvestCompletedProbeSlots(resources, worldState, true) &&
        publishedProbeMatches(sequenceBeforePressure, newestEastMeters) && countPendingProbes() == 0U;
    const bool publishedRetriedOrigin = gpu::publishAuthoritativeGpuOriginFootProbe(resources, worldState, true) &&
        resources.publishedProbeSequence == sequenceBeforePressure + 1ULL;
    std::printf(
        "[test-301] Origin pressure: skipped recorded slot=%d, preserved full ring=%d, "
        "harvested newest=%d, retried origin=%d\n",
        rejectedRecordedSlot, rejectedFullRing, recoveredFullRing, publishedRetriedOrigin
    );
    return rejectedRecordedSlot && rejectedFullRing && recoveredFullRing && publishedRetriedOrigin;
}

} // namespace

bool verifyProbeReadbackMapRecovery(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    render::simulation::SurfaceRegionPersistenceState persistence{};
    render::simulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
    const bool passed = verifyProbeReadbackRetry(resources, persistence, worldState);
    render::simulation::releaseGpuSimulationResources(resources);
    return passed;
}

} // namespace derivean::application::test
