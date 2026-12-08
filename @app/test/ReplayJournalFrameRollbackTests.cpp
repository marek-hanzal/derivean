#include "gpu/type/GpuSurfaceCellState.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "replay/fn/CommitSurfaceReplayFrame.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

namespace renderer = render::simulation;

constexpr std::size_t retainedRunLimit = 8U;
constexpr double longStepSeconds = 0.020;
constexpr double shortStepSeconds = 0.004;

struct ScopedSimulationResources {
    renderer::GpuSimulationResources state{};

    ~ScopedSimulationResources() {
        renderer::releaseGpuSimulationResources(state);
    }
};

bool sameReplayEvents(
    const renderer::CommittedSimulationEventLedger& first,
    const renderer::CommittedSimulationEventLedger& second
) {
    if (first.retainedStartEventIndex != second.retainedStartEventIndex ||
        first.totalCommittedEventCount != second.totalCommittedEventCount) {
        return false;
    }
    for (auto eventIndex = first.retainedStartEventIndex; eventIndex < first.totalCommittedEventCount; ++eventIndex) {
        renderer::CommittedSimulationEvent firstEvent{};
        renderer::CommittedSimulationEvent secondEvent{};
        if (!renderer::readCommittedSimulationEventAt(first, eventIndex, firstEvent) ||
            !renderer::readCommittedSimulationEventAt(second, eventIndex, secondEvent) ||
            firstEvent.isRadiativeCoolingEvent != secondEvent.isRadiativeCoolingEvent ||
            firstEvent.deltaSeconds != secondEvent.deltaSeconds ||
            firstEvent.startElapsedClock.epochSeconds != secondEvent.startElapsedClock.epochSeconds ||
            firstEvent.startElapsedClock.localSeconds != secondEvent.startElapsedClock.localSeconds) {
            return false;
        }
    }
    return true;
}

bool recordReplayJournal(
    const render::device::GraphicsDevice& graphicsDevice,
    renderer::SurfaceRegionPersistenceState& persistence,
    bool cancelAtCapacity
) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    ScopedSimulationResources resources;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, resources.state)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    renderer::resetSurfaceRegionPersistence(persistence, worldState, true);
    auto& journal = persistence.committedSimulationEvents;
    journal.maximumRetainedEventRuns = retainedRunLimit;

    const auto recordFrame = [&](double durationSeconds, bool radiative) -> SDL_GPUCommandBuffer* {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return nullptr;
        }
        worldState.pendingRadiativeTimeJumpSeconds = radiative ? durationSeconds : 0.0;
        if (!renderer::beginFrameSubmission(commandBuffer, resources.state, persistence, worldState)) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            renderer::trackSubmittedFence(resources.state, persistence, nullptr, false, &worldState);
            return nullptr;
        }
        const double stepSeconds = radiative
            ? 0.0
            : engine::world::consumeFrameSimulationDeltaSeconds(worldState, durationSeconds);
        renderer::dispatchFrameSimulation(
            commandBuffer, resources.state, persistence, worldState, stepSeconds,
            glm::vec3{0.0f, 5.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        return commandBuffer;
    };
    const auto submitFrame = [&](double durationSeconds) {
        SDL_GPUCommandBuffer* commandBuffer = recordFrame(durationSeconds, false);
        if (commandBuffer == nullptr) {
            return false;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        renderer::trackSubmittedFence(resources.state, persistence, fence, false, &worldState);
        return fence != nullptr;
    };
    for (std::size_t stepIndex = 0; stepIndex < retainedRunLimit; ++stepIndex) {
        if (!submitFrame(stepIndex % 2U == 0U ? longStepSeconds : shortStepSeconds)) {
            return false;
        }
    }
    if (journal.eventRuns.size() != retainedRunLimit ||
        journal.totalCommittedEventCount != retainedRunLimit || journal.retainedStartEventIndex != 0U ||
        journal.eventRuns.front().deltaSeconds != longStepSeconds) {
        std::fprintf(stderr, "[test-gpu] #219 fixture did not fill eight alternating runs\n");
        return false;
    }

    if (cancelAtCapacity) {
        const auto committedJournal = journal;
        const auto committedClock = engine::world::resolveWorldSimulationClock(worldState);
        for (const bool radiative : {false, true}) {
            SDL_GPUCommandBuffer* commandBuffer = recordFrame(longStepSeconds, radiative);
            if (commandBuffer == nullptr) {
                return false;
            }
            // Recording an anchor shift can also request compaction before the frame submits.
            renderer::compactCommittedSimulationEventLedger(persistence);
            const double recordedFirstStepSeconds = journal.eventRuns.empty() ? 0.0 : journal.eventRuns.front().deltaSeconds;
            const auto recordedRunCount = journal.eventRuns.size();
            const auto recordedEventCount = journal.totalCommittedEventCount;
            const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
            renderer::trackSubmittedFence(resources.state, persistence, nullptr, false, &worldState);

            const auto restoredClock = engine::world::resolveWorldSimulationClock(worldState);
            if (!cancelled || recordedRunCount != retainedRunLimit + 1U ||
                recordedEventCount != retainedRunLimit + 1U || recordedFirstStepSeconds != longStepSeconds ||
                journal.eventRuns.size() != retainedRunLimit || !sameReplayEvents(journal, committedJournal) ||
                restoredClock.epochSeconds != committedClock.epochSeconds ||
                restoredClock.localSeconds != committedClock.localSeconds ||
                worldState.completedSimulationSteps != retainedRunLimit) {
                std::fprintf(
                    stderr, "[test-gpu] #219 %s cancellation changed the journal: "
                    "first step before=%.3f s, while recording=%.3f s, after=%.3f s\n",
                    radiative ? "radiative" : "live", longStepSeconds, recordedFirstStepSeconds,
                    journal.eventRuns.empty() ? 0.0 : journal.eventRuns.front().deltaSeconds
                );
                return false;
            }
        }
    }

    if (!submitFrame(longStepSeconds)) {
        return false;
    }
    const bool submittedJournalIsBounded = journal.eventRuns.size() <= retainedRunLimit &&
        journal.totalCommittedEventCount == retainedRunLimit + 1U && journal.retainedStartEventIndex == 0U;
    if (!submittedJournalIsBounded) {
        std::fprintf(stderr, "[test-gpu] #219 confirmed journal violated the run bound or lost replay events\n");
    }
    return submittedJournalIsBounded;
}

struct ReplayReadback {
    std::vector<engine::gpu::GpuSurfaceCellState> surface;
    std::array<renderer::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> boundaryLedger{};
};

bool replayFromInitialSurface(
    const render::device::GraphicsDevice& graphicsDevice,
    renderer::SurfaceRegionPersistenceState& persistence,
    ReplayReadback& readback
) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    ScopedSimulationResources resources;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, resources.state)) {
        return false;
    }
    renderer::queueOrCompleteSurfaceReplay(
        resources.state, persistence, worldState, worldState.surfaceAnchor, 0U, retainedRunLimit + 1U, {}
    );
    const auto& replay = persistence.replayState;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    renderer::advanceReplayBudgetOnCommandBuffer(
        commandBuffer, resources.state, persistence, worldState, retainedRunLimit + 1U
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer::trackSubmittedFence(resources.state, persistence, fence, false, &worldState);
    return fence != nullptr && replay.awaitingArrivalProbe && replay.replayEventCursor == retainedRunLimit + 1U &&
        renderer::downloadActiveSurfaceStates(resources.state, readback.surface) &&
        renderer::downloadSurfaceBoundaryLedger(resources.state, readback.boundaryLedger);
}

} // namespace

bool verifyReplayJournalFrameRollback(const render::device::GraphicsDevice& graphicsDevice) {
    renderer::SurfaceRegionPersistenceState retriedPersistence;
    renderer::SurfaceRegionPersistenceState controlPersistence;
    if (!recordReplayJournal(graphicsDevice, retriedPersistence, true) ||
        !recordReplayJournal(graphicsDevice, controlPersistence, false)) {
        return false;
    }
    if (!sameReplayEvents(retriedPersistence.committedSimulationEvents, controlPersistence.committedSimulationEvents)) {
        std::fprintf(stderr, "[test-gpu] #219 journal after retry differs from uninterrupted submission\n");
        return false;
    }

    ReplayReadback retried;
    ReplayReadback control;
    const bool matches = replayFromInitialSurface(graphicsDevice, retriedPersistence, retried) &&
        replayFromInitialSurface(graphicsDevice, controlPersistence, control) &&
        retried.surface.size() == engine::gpu::gpuSurfaceTotalCellCount &&
        retried.surface.size() == control.surface.size() &&
        std::memcmp(retried.surface.data(), control.surface.data(), retried.surface.size() * sizeof(retried.surface[0])) == 0 &&
        std::memcmp(retried.boundaryLedger.data(), control.boundaryLedger.data(), sizeof(retried.boundaryLedger)) == 0;
    std::fprintf(matches ? stdout : stderr, "[test-gpu] #219 cancellation and same-backend replay after retry: %s\n",
        matches ? "PASS" : "FAIL");
    return matches;
}

} // namespace derivean::application::test
