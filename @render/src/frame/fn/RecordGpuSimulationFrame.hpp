#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include <glm/vec3.hpp>

namespace derivean::render::simulation {

// Operations on the GPU simulation state at the command-buffer boundary.
bool beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

bool dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
);

} // namespace derivean::render::simulation
