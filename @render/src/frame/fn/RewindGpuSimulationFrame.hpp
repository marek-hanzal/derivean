#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

bool capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds = 0.0
) noexcept;

void rollbackPendingFrameSubmission(
    GpuSimulationResources& resources
) noexcept;

// Rolls back the entire pending frame simulation transaction after a mid-step GPU recording failure
// while keeping the command buffer marked rejected so presentation submission preserves pre-frame state.
void rollbackRejectedFrameSimulationRecording(
    GpuSimulationResources& resources,
    bool retainDeferredPlanetReadback
) noexcept;

void rewindPreAppliedLiveStep(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
