#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::render::simulation {

void beginPlanetWriteOnCommandBuffer(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer
) noexcept {
    if (commandBuffer != nullptr && commandBuffer != resources.activeRecordingCommandBuffer) {
        resources.activeRecordingCommandBuffer = commandBuffer;
        const auto committedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
        );
        resources.protectedPreRecordPlanetBufferIndex = resources.activePlanetBufferIndex;
        resources.protectedPreRecordPlanetAtmosphereBufferIndex = resources.activePlanetAtmosphereBufferIndex;
        resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex =
            resources.activePlanetAtmosphereTracerBufferIndex;
        resources.gpuPlanetCommittedClock = committedClock;
        resources.gpuPlanetCommittedElapsedSeconds = derivean::simulation::time::toTotalSeconds(committedClock);
        resources.preRecordPlanetClock = committedClock;
        resources.preRecordPlanetElapsedSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        resources.preRecordPlanetStepCount = resources.gpuPlanetCommittedStepCount;
        resources.preRecordPlanetContinuumStepDurationSeconds = resources.planetContinuumStepDurationSeconds;
        resources.preRecordAtmosphereDynamicsSubstepDurationSeconds =
            resources.planetAtmosphereDynamicsSubstepDurationSeconds;
        resources.preRecordObservedGpuPeakAtmosphereWaveSpeedMetersPerSecond =
            resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond;
        resources.preRecordHasActiveAirborneOrPendingAtmosphereTracer =
            resources.hasActiveAirborneOrPendingAtmosphereTracer;
    }
}

} // namespace derivean::render::simulation
