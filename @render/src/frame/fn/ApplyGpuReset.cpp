#include "frame/fn/ApplyGpuReset.hpp"
#include "gpu/fn/BuildGpuPlanetAtmosphereBuffers.hpp"
#include "gpu/fn/BuildGpuPlanetBuffers.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"
#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"
#include "planet/fn/UploadPlanetReset.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>

namespace derivean::render::simulation {

bool applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) {
    if (!worldState.requiresGpuPlanetReset) {
        return true;
    }
    const auto planetCells = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
    const auto mantleLayers = engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
    const auto atmosphereCells =
        engine::gpu::buildGpuPlanetInitialAtmosphereCellStates(worldState.initialPlanetState);
    const auto atmosphereTracerCells =
        engine::gpu::buildGpuPlanetInitialAtmosphereTracerCellStates(worldState.initialPlanetState);
    const auto nextPlanetBufferIndex = selectWritablePlanetBufferIndex(resources);
    const auto nextAtmosphereBufferIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
    const auto nextAtmosphereTracerBufferIndex = selectWritablePlanetAtmosphereTracerBufferIndex(resources);
    if (!uploadPlanetResetStateWithinCommandBuffer(
            commandBuffer,
            resources,
            nextPlanetBufferIndex,
            nextAtmosphereBufferIndex,
            nextAtmosphereTracerBufferIndex,
            planetCells,
            mantleLayers,
            atmosphereCells,
            atmosphereTracerCells
        ) ||
        !clearAtmospherePeakWaveSpeedTelemetryOnCommandBuffer(commandBuffer, resources)) {
        std::fprintf(stderr, "[render] Could not stage the GPU planet reset. It remains pending.\n");
        return false;
    }

    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
    resources.activePlanetBufferIndex = nextPlanetBufferIndex;
    resources.activePlanetAtmosphereBufferIndex = nextAtmosphereBufferIndex;
    resources.activePlanetAtmosphereTracerBufferIndex = nextAtmosphereTracerBufferIndex;
    resources.hasActiveAirborneOrPendingAtmosphereTracer =
        hasActiveAirborneOrPendingAtmosphereTracer(atmosphereTracerCells);
    resources.gpuPlanetCommittedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.initialPlanetState.elapsedSimulationClock, worldState.initialPlanetState.elapsedTimeSeconds
    );
    resources.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
    resources.gpuPlanetCommittedStepCount = worldState.initialPlanetState.completedStepCount;
    resources.planetContinuumStepDurationSeconds = 0.0;
    resources.planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    initializeAtmosphereDynamicsSpeedBoundFromInitialState(resources, worldState);
    resources.pendingFrameSubmission.recordedPlanetReset = true;
    resources.deferredPlanetReadbackRequested = true;
    worldState.requiresGpuPlanetReset = false;
    return true;
}

} // namespace derivean::render::simulation
