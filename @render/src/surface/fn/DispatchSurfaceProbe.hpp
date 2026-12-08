#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include <glm/vec3.hpp>

namespace derivean::render::simulation {

// Executes the GPU crosshair raymarch (with exact D1..D3 smooth bilinear & D3 live Delaunay morph)
// plus 32x32 fine (+/-2 m) and exact D0-complete 32x32 coarse (+/-16 m) solid-height collision patches (#108, #110).
bool dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept;

} // namespace derivean::render::simulation
