#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "time/type/SimulationClock.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

namespace {

derivean::simulation::time::SimulationClock resolveClockBeforePreAppliedLiveStep(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& worldClock,
    double stepDeltaSeconds
) noexcept {
    const auto reconstructedClock = derivean::simulation::time::clampNonNegativeSimulationClock(
        derivean::simulation::time::advanceSimulationClock(worldClock, -stepDeltaSeconds)
    );
    const auto previousStepCount =
        (worldState.completedSimulationSteps > 0ULL) ? (worldState.completedSimulationSteps - 1ULL) : 0ULL;
    if (resources.gpuPlanetCommittedStepCount != previousStepCount) {
        return reconstructedClock;
    }
    const auto gpuClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
    );
    const double toleranceSeconds = derivean::simulation::astronomy::computeEpochTransitionToleranceSeconds(
        reconstructedClock, derivean::simulation::time::toTotalSeconds(reconstructedClock)
    );
    return std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
        gpuClock, reconstructedClock
    )) <= toleranceSeconds ? gpuClock : reconstructedClock;
}

} // namespace

bool capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds
) noexcept {
    if (commandBuffer == nullptr) {
        return false;
    }
    auto& snapshot = resources.pendingFrameSubmission;
    if (snapshot.commandBuffer != nullptr) {
        return snapshot.commandBuffer == commandBuffer && snapshot.worldState == &worldState;
    }
    const auto resolvedWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const auto resolvedGpuCommittedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
    );
    derivean::simulation::time::SimulationClock preRecordElapsedSimulationClock = resolvedWorldClock;
    std::uint64_t preRecordCompletedSimulationSteps = worldState.completedSimulationSteps;
    if (preAppliedStepDeltaSeconds > 0.0) {
        preRecordElapsedSimulationClock =
            resolveClockBeforePreAppliedLiveStep(resources, worldState, resolvedWorldClock, preAppliedStepDeltaSeconds);
        if (preRecordCompletedSimulationSteps > 0ULL) {
            --preRecordCompletedSimulationSteps;
        }
    }

    snapshot.commandBuffer = commandBuffer;
    snapshot.worldState = &worldState;
    snapshot.worldElapsedSimulationClock = preRecordElapsedSimulationClock;
    snapshot.worldCompletedSimulationSteps = preRecordCompletedSimulationSteps;
    snapshot.worldMicroStepAccumulatorSeconds = worldState.microStepAccumulatorSeconds;
    snapshot.worldPendingSingleStepCount = worldState.pendingSingleStepCount;
    snapshot.worldOrbitalTimeJump = worldState.orbitalTimeJump;
    snapshot.worldPendingRadiativeTimeJumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
    snapshot.worldRequiresGpuPlanetReset = worldState.requiresGpuPlanetReset;
    snapshot.recordedPlanetReset = false;
    snapshot.recordedOrbitalTimeJump = false;
    snapshot.simulationRecordingRejected = false;
    snapshot.activePlanetBufferIndex = resources.activePlanetBufferIndex;
    snapshot.activePlanetAtmosphereBufferIndex = resources.activePlanetAtmosphereBufferIndex;
    snapshot.activePlanetAtmosphereTracerBufferIndex = resources.activePlanetAtmosphereTracerBufferIndex;
    snapshot.gpuPlanetCommittedClock = resolvedGpuCommittedClock;
    snapshot.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resolvedGpuCommittedClock);
    snapshot.gpuPlanetCommittedStepCount = resources.gpuPlanetCommittedStepCount;
    snapshot.planetContinuumStepDurationSeconds = resources.planetContinuumStepDurationSeconds;
    snapshot.planetAtmosphereDynamicsSubstepDurationSeconds =
        resources.planetAtmosphereDynamicsSubstepDurationSeconds;
    snapshot.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond =
        resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond;
    snapshot.cachedAtmosphereDynamicsSpeedBound = resources.cachedAtmosphereDynamicsSpeedBound;
    snapshot.hasActiveAirborneOrPendingAtmosphereTracer = resources.hasActiveAirborneOrPendingAtmosphereTracer;
    snapshot.deferredPlanetReadbackRequested = resources.deferredPlanetReadbackRequested;
    return true;
}

namespace {

void restoreFrameSubmissionStateFromSnapshot(
    GpuSimulationResources& resources,
    const FrameSubmissionRollbackSnapshot& snapshot
) noexcept {
    auto& world = *snapshot.worldState;
    engine::world::setWorldSimulationClock(world, snapshot.worldElapsedSimulationClock);
    world.completedSimulationSteps = snapshot.worldCompletedSimulationSteps;
    world.microStepAccumulatorSeconds = snapshot.worldMicroStepAccumulatorSeconds;
    world.pendingSingleStepCount = snapshot.worldPendingSingleStepCount;
    world.orbitalTimeJump = snapshot.worldOrbitalTimeJump;
    world.pendingRadiativeTimeJumpSeconds = snapshot.worldPendingRadiativeTimeJumpSeconds;
    world.requiresGpuPlanetReset = snapshot.worldRequiresGpuPlanetReset;

    resources.activePlanetBufferIndex = snapshot.activePlanetBufferIndex;
    resources.activePlanetAtmosphereBufferIndex = snapshot.activePlanetAtmosphereBufferIndex;
    resources.activePlanetAtmosphereTracerBufferIndex = snapshot.activePlanetAtmosphereTracerBufferIndex;
    resources.gpuPlanetCommittedClock = snapshot.gpuPlanetCommittedClock;
    resources.gpuPlanetCommittedElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.gpuPlanetCommittedStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.planetContinuumStepDurationSeconds = snapshot.planetContinuumStepDurationSeconds;
    resources.planetAtmosphereDynamicsSubstepDurationSeconds =
        snapshot.planetAtmosphereDynamicsSubstepDurationSeconds;
    resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond =
        snapshot.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond;
    resources.planetAtmospherePeakWaveSpeedTelemetryValid = false;
    resources.cachedAtmosphereDynamicsSpeedBound = snapshot.cachedAtmosphereDynamicsSpeedBound;
    resources.hasActiveAirborneOrPendingAtmosphereTracer = snapshot.hasActiveAirborneOrPendingAtmosphereTracer;
    resources.preRecordHasActiveAirborneOrPendingAtmosphereTracer = snapshot.hasActiveAirborneOrPendingAtmosphereTracer;
    resources.deferredPlanetReadbackRequested = snapshot.deferredPlanetReadbackRequested;
}

} // namespace

void rollbackPendingFrameSubmission(
    GpuSimulationResources& resources
) noexcept {
    const auto snapshot = resources.pendingFrameSubmission;
    if (snapshot.commandBuffer == nullptr) {
        return;
    }
    restoreFrameSubmissionStateFromSnapshot(resources, snapshot);
    resources.pendingFrameSubmission = {};
}

void rollbackRejectedFrameSimulationRecording(
    GpuSimulationResources& resources,
    bool retainDeferredPlanetReadback
) noexcept {
    const auto snapshot = resources.pendingFrameSubmission;
    if (snapshot.commandBuffer == nullptr) {
        return;
    }
    const bool hadRecordedReadback = resources.recordedPlanetReadback.has_value();
    resources.recordedPlanetReadback.reset();
    restoreFrameSubmissionStateFromSnapshot(resources, snapshot);
    resources.deferredPlanetReadbackRequested =
        snapshot.deferredPlanetReadbackRequested || retainDeferredPlanetReadback || hadRecordedReadback;
    resources.pendingFrameSubmission.recordedPlanetReset = false;
    resources.pendingFrameSubmission.recordedOrbitalTimeJump = false;
    resources.pendingFrameSubmission.simulationRecordingRejected = true;
}

void rewindPreAppliedLiveStep(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0) {
        return;
    }
    const auto clock = engine::world::resolveWorldSimulationClock(worldState);
    engine::world::setWorldSimulationClock(
        worldState,
        resolveClockBeforePreAppliedLiveStep(resources, worldState, clock, stepDeltaSeconds)
    );
    if (worldState.completedSimulationSteps > 0ULL) {
        --worldState.completedSimulationSteps;
    }
}

} // namespace derivean::render::simulation
