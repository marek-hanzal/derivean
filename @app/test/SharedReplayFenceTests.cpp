#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "replay/service/ReplayFenceTimingObserver.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>

namespace derivean::application::test {

namespace {

bool verifySharedFenceReleaseOrder(const render::device::GraphicsDevice& graphicsDevice, bool replayFirst) {
    namespace renderer = render::simulation;
    struct ScopedSimulationResources {
        renderer::GpuSimulationResources state{};

        ~ScopedSimulationResources() {
            renderer::releaseGpuSimulationResources(state);
        }
    } scopedResources;
    auto& resources = scopedResources.state;
    renderer::SurfaceRegionPersistenceState persistence;
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    const auto dispatchStartNanoseconds = static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
    constexpr double stepSeconds = engine::world::kCanonicalMicroStepSeconds;
    engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
    ++worldState.completedSimulationSteps;
    // Isolate planet and replay ownership so a probe cannot keep the fence alive for either one.
    SDL_GPUBuffer* probeOutputBuffer = resources.probeOutputBuffer;
    resources.probeOutputBuffer = nullptr;
    renderer::dispatchFrameSimulation(
        commandBuffer, resources, persistence, worldState, stepSeconds,
        glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, true
    );
    resources.probeOutputBuffer = probeOutputBuffer;

    SDL_GPUFence* sharedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer::trackSubmittedFence(resources, persistence, sharedFence, true, &worldState);
    if (sharedFence == nullptr || resources.pendingPlanetReadbackFence != sharedFence ||
        renderer::isFenceReferencedByProbeRing(resources, sharedFence)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#161): submission did not own a planet-only fence\n");
        return false;
    }
    const auto asynchronousGeneration = resources.pendingPlanetReadback.generation;
    // Register the replay owner at the submission boundary even if the GPU already signaled.
    // The test can then verify ownership without depending on the timing of the submission thread.
    renderer::ReplayFenceTimingObserver timingObserver;
    timingObserver.configureDevice(graphicsDevice.deviceHandle());
    if (!timingObserver.registerSubmissionFence(sharedFence)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#161): replay observer rejected the shared fence\n");
        return false;
    }
    resources.pendingReplayTimingSubmissions.push_back({sharedFence, 1U, dispatchStartNanoseconds});

    bool synchronized = false;
    if (replayFirst) {
        renderer::harvestCompletedReplayTimingSubmissions(resources, persistence, &timingObserver, true);
    } else {
        synchronized = renderer::syncCurrentPlanetStateBlocking(resources, worldState);
    }
    const bool planetOwnsFence = resources.pendingPlanetReadbackFence == sharedFence;
    const bool replayOwnsFence = renderer::isFenceReferencedByReplayTiming(resources, sharedFence);
    const bool retainedByLastOwner = planetOwnsFence == replayFirst && replayOwnsFence != replayFirst &&
        resources.pendingRetiredSubmissionFences.empty();
    if (!retainedByLastOwner) {
        // If a regression queued a borrowed fence, leave release to its existing owner during teardown.
        if (planetOwnsFence || replayOwnsFence) {
            std::erase(resources.pendingRetiredSubmissionFences, sharedFence);
        }
        std::fprintf(stderr, "[test-gpu] FAILED (#161 replay first=%d): remaining owner lost its fence\n", replayFirst);
        return false;
    }

    if (replayFirst) {
        synchronized = renderer::syncCurrentPlanetStateBlocking(resources, worldState);
    } else {
        renderer::harvestCompletedReplayTimingSubmissions(resources, persistence, &timingObserver, true);
    }
    const bool ownershipCleared = resources.pendingPlanetReadbackFence == nullptr &&
        resources.pendingPlanetReadback.generation == 0ULL && resources.pendingReplayTimingSubmissions.empty();
    const bool retiredOnce = resources.pendingRetiredSubmissionFences.size() == 1U &&
        resources.pendingRetiredSubmissionFences.front() == sharedFence;
    renderer::retireCompletedSubmissionFences(resources, true);
    const bool currentSnapshotPublished = synchronized &&
        resources.publishedPlanetReadbackGeneration > asynchronousGeneration &&
        worldState.latestPlanetDiagnostics.completedStepCount == 1ULL &&
        worldState.lastSyncedPlanetTimeSeconds == stepSeconds &&
        !renderer::harvestCompletedPlanetReadback(resources, worldState, false);
    const bool passed = currentSnapshotPublished && ownershipCleared && retiredOnce &&
        resources.pendingRetiredSubmissionFences.empty();
    std::printf(
        "[test-gpu] #161 %s first: publish=%d, owners cleared=%d, retired once=%d (%s)\n",
        replayFirst ? "replay" : "planet", currentSnapshotPublished, ownershipCleared, retiredOnce,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifySharedReplayFenceRetirement(const render::device::GraphicsDevice& graphicsDevice) {
    const bool planetFirst = verifySharedFenceReleaseOrder(graphicsDevice, false);
    const bool replayFirst = verifySharedFenceReleaseOrder(graphicsDevice, true);
    return planetFirst && replayFirst;
}

} // namespace derivean::application::test
