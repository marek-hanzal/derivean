#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

void capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds = 0.0
) noexcept;

void rollbackPendingFrameSubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState
) noexcept;

void rewindPreAppliedLiveStep(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
