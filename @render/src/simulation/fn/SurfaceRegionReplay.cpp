#include "simulation/fn/SurfaceRegionReplay.hpp"

#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include <algorithm>

namespace derivean::render::simulation {

void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maxReplayEvents
) {
    auto& replay = persistence.replayState;
    if (!replay.isActive || commandBuffer == nullptr) {
        return;
    }

    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    std::uint32_t executedThisCall = 0U;

    while (replay.replayEventCursor < totalEvents && executedThisCall < maxReplayEvents) {
        while (replay.shiftHistoryCursor < replay.replayShifts.size() &&
               replay.replayShifts[replay.shiftHistoryCursor].eventIndex == replay.replayEventCursor) {
            const RecordedSurfaceShift& recordedShift = replay.replayShifts[replay.shiftHistoryCursor];
            dispatchSurfaceShift(
                commandBuffer,
                resources,
                recordedShift.deltaEastMeters,
                recordedShift.deltaNorthMeters,
                recordedShift.planetFallbackState
            );
            ++replay.shiftHistoryCursor;
        }

        const CommittedSimulationEvent& event =
            persistence.committedSimulationEvents[static_cast<std::size_t>(replay.replayEventCursor)];
        if (event.isRadiativeCoolingEvent) {
            dispatchSurfaceRadiativeCoolingPass(commandBuffer, resources, worldState, event.deltaSeconds);
        } else {
            dispatchSurfacePhysicsSubsteps(commandBuffer, resources, worldState, event.deltaSeconds);
        }
        ++replay.replayEventCursor;
        ++executedThisCall;
    }

    if (replay.replayEventCursor >= totalEvents) {
        while (replay.shiftHistoryCursor < replay.replayShifts.size() &&
               replay.replayShifts[replay.shiftHistoryCursor].eventIndex <= totalEvents) {
            const RecordedSurfaceShift& recordedShift = replay.replayShifts[replay.shiftHistoryCursor];
            dispatchSurfaceShift(
                commandBuffer,
                resources,
                recordedShift.deltaEastMeters,
                recordedShift.deltaNorthMeters,
                recordedShift.planetFallbackState
            );
            ++replay.shiftHistoryCursor;
        }
        replay.isActive = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
    } else {
        const double totalSpan = static_cast<double>(
            std::max<std::uint64_t>(1ULL, totalEvents - replay.replayStartEventIndex)
        );
        const double completedSpan = static_cast<double>(replay.replayEventCursor - replay.replayStartEventIndex);
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = std::clamp(completedSpan / totalSpan, 0.0, 0.99);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
}

void queueOrCompleteSurfaceReplay(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay
) {
    const std::uint64_t remainingEvents =
        (executedStepCount > replayStartEvent) ? (executedStepCount - replayStartEvent) : 0ULL;
    if (remainingEvents == 0ULL && shiftsToReplay.empty()) {
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
        return;
    }

    persistence.replayState.isActive = true;
    persistence.replayState.replayEventCursor = replayStartEvent;
    persistence.replayState.replayStartEventIndex = replayStartEvent;
    persistence.replayState.shiftHistoryCursor = 0U;
    persistence.replayState.replayShifts = std::move(shiftsToReplay);
    worldState.pendingSurfaceTransition.isReplayInProgress = true;
    worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
    worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;

    if (remainingEvents <= static_cast<std::uint64_t>(persistence.replayStepBudgetPerFrame)) {
        SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        advanceReplayBudgetOnCommandBuffer(
            replayCommandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }
    }
}

} // namespace derivean::render::simulation
