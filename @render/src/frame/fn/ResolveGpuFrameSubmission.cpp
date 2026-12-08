#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <utility>

namespace derivean::render::simulation {

void resolveGpuFrameSubmissionFence(
    GpuSimulationResources& resources,
    SDL_GPUFence* submittedFence,
    bool observeOrbitalTimeJumpCompletion
) noexcept {
    resources.activeRecordingCommandBuffer = nullptr;
    resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.protectedPreRecordPlanetAtmosphereBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    const auto recordedPlanetReadback = std::exchange(resources.recordedPlanetReadback, std::nullopt);
    if (submittedFence == nullptr) {
        const bool retryPlanetReadback =
            recordedPlanetReadback.has_value() || resources.deferredPlanetReadbackRequested;
        rollbackPendingFrameSubmission(resources);
        resources.deferredPlanetReadbackRequested =
            resources.deferredPlanetReadbackRequested || retryPlanetReadback;
        retireCompletedSubmissionFences(resources, false);
        return;
    }

    const auto frame = std::exchange(resources.pendingFrameSubmission, {});
    if (frame.simulationRecordingRejected) {
        retireCompletedSubmissionFences(resources, false);
        enqueueOrReleaseRetiredSubmissionFence(resources, submittedFence);
        return;
    }
    if (frame.recordedPlanetReset) {
        auto& world = *frame.worldState;
        world.currentPlanetState = world.initialPlanetState;
        world.lastSynchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            world.currentPlanetState.elapsedSimulationClock, world.currentPlanetState.elapsedTimeSeconds
        );
        world.lastSyncedPlanetTimeSeconds = derivean::simulation::time::toTotalSeconds(world.lastSynchronizedPlanetClock);
        world.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            world.planetGrid, world.planetConfiguration, world.currentPlanetState
        );
        // An older asynchronous copy may still own the transfer buffer. Its generation can no longer publish.
        resources.publishedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
    }

    bool fenceOwned = false;
    if (observeOrbitalTimeJumpCompletion && frame.recordedOrbitalTimeJump &&
        resources.pendingOrbitalTimeJumpFence == nullptr) {
        resources.pendingOrbitalTimeJumpFence = submittedFence;
        fenceOwned = true;
    }
    if (recordedPlanetReadback && resources.pendingPlanetReadbackFence == nullptr) {
        resources.pendingPlanetReadbackFence = submittedFence;
        resources.pendingPlanetReadback = *recordedPlanetReadback;
        resources.pendingPlanetReadback.generation = resources.nextPlanetReadbackGeneration++;
        fenceOwned = true;
    }

    retireCompletedSubmissionFences(resources, false);
    if (!fenceOwned) {
        enqueueOrReleaseRetiredSubmissionFence(resources, submittedFence);
    }
}

} // namespace derivean::render::simulation
