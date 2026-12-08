#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Commits any pending GPU planet/surface resets onto `commandBuffer` before recording jumps, orbital warp,
// or live steps so same-frame Reset + Jump input preserves exact causal ordering (#91).
// Returns false if a pending planet or joint planet+surface reset fails to stage/record atomically onto
// `commandBuffer`, leaving `requiresGpuPlanetReset`, `requiresGpuSurfaceReset`, pending jumps, active GPU
// buffers, and committed epochs intact for retry (#134).
bool applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
