#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "planet/fn/DispatchOrbitalTimeWarp.hpp"
#include "planet/fn/DispatchPlanetAtmosphereDynamics.hpp"
#include "planet/fn/DispatchRadiativeTimeJump.hpp"
#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"
#include "planet/fn/TransferPlanetAtmosphereTracerSnapshot.hpp"
#include "planet/fn/TransferPlanetSnapshot.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include <cmath>

namespace derivean::render::simulation {

GpuSimulationEngine::~GpuSimulationEngine() {
    shutdown();
}

bool GpuSimulationEngine::initialize(
    const device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState
) {
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources_)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    const auto initialWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const double initialWorldElapsedSeconds = derivean::simulation::time::toTotalSeconds(initialWorldClock);
    resources_.preRecordPlanetClock = initialWorldClock;
    resources_.preRecordPlanetElapsedSeconds = initialWorldElapsedSeconds;
    resources_.preRecordPlanetStepCount = worldState.completedSimulationSteps;
    resources_.preRecordPlanetContinuumStepDurationSeconds = 0.0;
    resources_.preRecordAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    resources_.gpuPlanetCommittedClock = initialWorldClock;
    resources_.gpuPlanetCommittedElapsedSeconds = initialWorldElapsedSeconds;
    resources_.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
    resources_.planetContinuumStepDurationSeconds = 0.0;
    resources_.planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    return true;
}

void GpuSimulationEngine::shutdown() noexcept {
    releaseGpuSimulationResources(resources_);
}

bool GpuSimulationEngine::beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState
) {
    return simulation::beginFrameSubmission(commandBuffer, resources_, worldState);
}

bool GpuSimulationEngine::dispatchRadiativeTimeJump(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr ||
        !std::isfinite(jumpDeltaSeconds) || jumpDeltaSeconds <= 0.0) {
        return false;
    }
    const double unconsumedSeconds =
        dispatchRadiativeTimeJumpOnResources(commandBuffer, resources_, worldState, jumpDeltaSeconds);
    worldState.pendingRadiativeTimeJumpSeconds += unconsumedSeconds;
    return unconsumedSeconds <= 1.0e-9;
}

std::uint32_t GpuSimulationEngine::dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumMacroStepsPerFrame
) {
    return simulation::dispatchOrbitalTimeWarpBudget(
        commandBuffer, resources_, worldState, maximumMacroStepsPerFrame
    );
}

bool GpuSimulationEngine::downloadActivePlanetAndMantleStates(
    std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
    std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputPlanetMantleLayerStates,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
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
    const std::uint32_t residentPlanetBufferIndex =
        unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources_.activeRecordingCommandBuffer
            ? resources_.protectedPreRecordPlanetBufferIndex
            : resources_.activePlanetBufferIndex;
    return simulation::downloadPlanetStateAndMantleBlocking(
        resources_,
        residentPlanetBufferIndex,
        outputPlanetCellStates.data(),
        planetStateByteCount,
        outputPlanetMantleLayerStates.data(),
        mantleLayerByteCount
    );
}

bool GpuSimulationEngine::downloadActivePlanetAtmosphereStates(
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState>& outputPlanetAtmosphereCellStates,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) const {
    if (resources_.gpuDevice == nullptr || resources_.planetCellCount == 0U) {
        return false;
    }
    outputPlanetAtmosphereCellStates.resize(resources_.planetCellCount);
    const std::uint32_t atmosphereStateByteCount =
        resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereCellState));
    const std::uint32_t residentAtmosphereBufferIndex =
        unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources_.activeRecordingCommandBuffer
            ? resources_.protectedPreRecordPlanetAtmosphereBufferIndex
            : resources_.activePlanetAtmosphereBufferIndex;
    return simulation::downloadPlanetAtmosphereStateBlocking(
        resources_,
        residentAtmosphereBufferIndex,
        outputPlanetAtmosphereCellStates.data(),
        atmosphereStateByteCount
    );
}

bool GpuSimulationEngine::downloadActivePlanetAtmosphereTracerStates(
    std::vector<engine::gpu::GpuPlanetAtmosphereTracerCellState>& outputPlanetAtmosphereTracerCellStates,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) const {
    if (resources_.gpuDevice == nullptr || resources_.planetCellCount == 0U) {
        return false;
    }
    outputPlanetAtmosphereTracerCellStates.resize(resources_.planetCellCount);
    const std::uint32_t tracerStateByteCount = resources_.planetCellCount *
        static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState));
    const std::uint32_t residentAtmosphereTracerBufferIndex =
        unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources_.activeRecordingCommandBuffer
            ? resources_.protectedPreRecordPlanetAtmosphereTracerBufferIndex
            : resources_.activePlanetAtmosphereTracerBufferIndex;
    return simulation::downloadPlanetAtmosphereTracerStateBlocking(
        resources_,
        residentAtmosphereTracerBufferIndex,
        outputPlanetAtmosphereTracerCellStates.data(),
        tracerStateByteCount
    );
}

bool GpuSimulationEngine::syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState) {
    return simulation::syncCurrentPlanetStateBlocking(resources_, worldState);
}

bool GpuSimulationEngine::dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    bool requestPlanetDiagnosticsReadback
) {
    return simulation::dispatchFrameSimulation(
        commandBuffer,
        resources_,
        worldState,
        stepDeltaSeconds,
        requestPlanetDiagnosticsReadback
    );
}

void GpuSimulationEngine::trackSubmittedFence(
    SDL_GPUFence* submittedFence,
    bool observeOrbitalTimeJumpCompletion
) noexcept {
    resolveGpuFrameSubmissionFence(resources_, submittedFence, observeOrbitalTimeJumpCompletion);
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    // Harvest completed async planet+mantle readback atomically (cells + mantle + epoch + diagnostics + generation, #142).
    harvestCompletedPlanetReadback(resources_, worldState, waitForCompletion);
    retireOrbitalTimeJumpFence(resources_, waitForCompletion);
    retireCompletedSubmissionFences(resources_, waitForCompletion);
}

derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule
GpuSimulationEngine::planAtmosphereDynamicsChunkSchedule(
    const engine::world::SimulationWorldState& worldState,
    double remainingStepDeltaSeconds
) const noexcept {
    return planPlanetAtmosphereDynamicsChunkSchedule(resources_, worldState, remainingStepDeltaSeconds);
}

} // namespace derivean::render::simulation
