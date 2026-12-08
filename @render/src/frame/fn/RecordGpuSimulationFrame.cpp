#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "frame/fn/ApplyGpuReset.hpp"
#include "planet/fn/DispatchRadiativeTimeJump.hpp"
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "readback/fn/RecordPlanetReadback.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <utility>

namespace derivean::render::simulation {

bool beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return false;
    }
    return capturePendingFrameSubmissionSnapshot(commandBuffer, resources, worldState) &&
        applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, worldState);
}

bool dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    bool requestPlanetDiagnosticsReadback
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (resources.pendingFrameSubmission.commandBuffer == commandBuffer &&
        resources.pendingFrameSubmission.simulationRecordingRejected) {
        return false;
    }

    if (!capturePendingFrameSubmissionSnapshot(commandBuffer, resources, worldState, stepDeltaSeconds) ||
        !applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, worldState)) {
        rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
        return false;
    }

    bool forcePlanetDiagnosticsReadback = requestPlanetDiagnosticsReadback;
    if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
        // A queued jump precedes the live tick the caller already advanced.
        rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
        const double jumpSeconds = std::exchange(worldState.pendingRadiativeTimeJumpSeconds, 0.0);
        worldState.pendingRadiativeTimeJumpSeconds =
            dispatchRadiativeTimeJumpOnResources(commandBuffer, resources, worldState, jumpSeconds);
        resources.deferredPlanetReadbackRequested = true;
        if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
            return false;
        }
        if (stepDeltaSeconds > 0.0) {
            engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
            ++worldState.completedSimulationSteps;
        }
        forcePlanetDiagnosticsReadback = true;
    }

    if (stepDeltaSeconds > 0.0) {
        const auto currentWorldClock = engine::world::resolveWorldSimulationClock(worldState);
        const auto stepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
            derivean::simulation::time::advanceSimulationClock(currentWorldClock, -stepDeltaSeconds)
        );
        bool mutatedCommittedWorkingSlots = false;
        if (!dispatchPlanetContinuumStep(
                commandBuffer, resources, worldState, stepStartClock, stepDeltaSeconds, mutatedCommittedWorkingSlots
            )) {
            if (mutatedCommittedWorkingSlots) {
                // Any working-slot mutation before rejection invalidates earlier unsubmitted microsteps on
                // this command buffer. Roll back the whole frame transaction to the untouched pre-record slots.
                rollbackRejectedFrameSimulationRecording(resources, forcePlanetDiagnosticsReadback);
            } else {
                // Callers pre-advance the live clock. Restore the clock for the rejected step.
                rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
                resources.deferredPlanetReadbackRequested =
                    resources.deferredPlanetReadbackRequested || forcePlanetDiagnosticsReadback;
            }
            return false;
        }
    }

    recordPlanetReadback(commandBuffer, resources, forcePlanetDiagnosticsReadback);
    return true;
}

} // namespace derivean::render::simulation
