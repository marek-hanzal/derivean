#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "planet/atmosphere/type/AtmosphereDynamicsSubstepSchedule.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

class GpuSimulationEngine {
public:
    GpuSimulationEngine() = default;
    ~GpuSimulationEngine();

    GpuSimulationEngine(const GpuSimulationEngine&) = delete;
    GpuSimulationEngine& operator=(const GpuSimulationEngine&) = delete;

    bool initialize(
        const device::GraphicsDevice& graphicsDevice,
        engine::world::SimulationWorldState& worldState
    );
    void shutdown() noexcept;


    // Snapshots the frame for rollback and reports whether simulation steps can be recorded.
    bool beginFrameSubmission(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState
    );

    bool dispatchFrameSimulation(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double stepDeltaSeconds,
        bool requestPlanetDiagnosticsReadback
    );

    bool dispatchRadiativeTimeJump(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        double jumpDeltaSeconds
    );
    // Advances orbit-only planetary evolution within the per-frame GPU work and canonical step limits.
    std::uint32_t dispatchOrbitalTimeWarpBudget(
        SDL_GPUCommandBuffer* commandBuffer,
        engine::world::SimulationWorldState& worldState,
        std::uint32_t maximumMacroStepsPerFrame = 8U
    );

    // Pass the open frame to inspect its last submitted planet and mantle pair.
    bool downloadActivePlanetAndMantleStates(
        std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
        std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputPlanetMantleLayerStates,
        SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
    ) const;
    // Pass the open frame to inspect its last submitted 2-layer atmosphere state.
    bool downloadActivePlanetAtmosphereStates(
        std::vector<engine::gpu::GpuPlanetAtmosphereCellState>& outputPlanetAtmosphereCellStates,
        SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
    ) const;
    // Pass the open frame to inspect its last submitted 2-layer atmospheric tracer state (#385).
    bool downloadActivePlanetAtmosphereTracerStates(
        std::vector<engine::gpu::GpuPlanetAtmosphereTracerCellState>& outputPlanetAtmosphereTracerCellStates,
        SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
    ) const;
    bool syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState);
    void trackSubmittedFence(
        SDL_GPUFence* submittedFence,
        bool observeOrbitalTimeJumpCompletion = false
    ) noexcept;
    void pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion);

    bool hasUnresolvedFrameSubmission() const noexcept {
        return resources_.pendingFrameSubmission.commandBuffer != nullptr ||
            resources_.activeRecordingCommandBuffer != nullptr;
    }

    bool wasFrameSimulationRecordingRolledBack() const noexcept {
        return resources_.pendingFrameSubmission.simulationRecordingRejected;
    }

    bool hasOrbitalTimeJumpBatchInFlight() const noexcept {
        return resources_.pendingOrbitalTimeJumpFence != nullptr;
    }

    bool hasActiveAirborneOrPendingAtmosphereTracer() const noexcept {
        return resources_.hasActiveAirborneOrPendingAtmosphereTracer;
    }

    SDL_GPUBuffer* activePlanetCellStateBuffer() const noexcept {
        return resources_.planetCellStateBuffers[resources_.activePlanetBufferIndex];
    }
    SDL_GPUBuffer* activePlanetMantleLayerBuffer() const noexcept {
        return resources_.planetMantleLayerBuffers[resources_.activePlanetBufferIndex];
    }
    SDL_GPUBuffer* activePlanetAtmosphereBuffer() const noexcept {
        return resources_.planetAtmosphereCellStateBuffers[resources_.activePlanetAtmosphereBufferIndex];
    }
    SDL_GPUBuffer* activePlanetAtmosphereTracerBuffer() const noexcept {
        return resources_.planetAtmosphereTracerCellStateBuffers[resources_.activePlanetAtmosphereTracerBufferIndex];
    }
    SDL_GPUBuffer* planetGlobeVertexBuffer() const noexcept { return resources_.planetGlobeVertexBuffer; }
    SDL_GPUBuffer* orbitalGlobeBoundsBuffer() const noexcept { return resources_.orbitalGlobeBoundsBuffer; }
    std::uint32_t orbitalGlobeBoundsCount() const noexcept { return resources_.orbitalGlobeBoundsCount; }
    std::uint32_t planetGlobeVertexCount() const noexcept { return resources_.planetGlobeVertexCount; }
    SDL_GPUBuffer* materialTableBuffer() const noexcept { return resources_.materialTableBuffer; }
    const derivean::simulation::pipeline::CompiledProductionSimulationPlan& compiledExecutionPlan() const noexcept {
        return resources_.executionPlan;
    }
    const SimulationExecutionDispatchTrace& executionDispatchTrace() const noexcept {
        return resources_.executionDispatchTrace;
    }
    const derivean::simulation::planet::AtmosphereDynamicsWaveSpeedBound&
    cachedAtmosphereDynamicsSpeedBound() const noexcept {
        return resources_.cachedAtmosphereDynamicsSpeedBound;
    }
    double observedGpuPeakAtmosphereWaveSpeedMetersPerSecond() const noexcept {
        return resources_.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond;
    }
    derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule planAtmosphereDynamicsChunkSchedule(
        const engine::world::SimulationWorldState& worldState,
        double remainingStepDeltaSeconds
    ) const noexcept;
private:
    GpuSimulationResources resources_{};
};

} // namespace derivean::render::simulation
