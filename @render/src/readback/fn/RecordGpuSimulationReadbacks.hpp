#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include <glm/vec3.hpp>

namespace derivean::render::simulation {

// Records the probe ray and any requested planet snapshot with one shared copy pass.
void recordGpuSimulationReadbacks(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool activeSurfaceReady,
    bool hasUnsyncedLiveSurfaceShift,
    bool forcePlanetDiagnosticsReadback
);

} // namespace derivean::render::simulation
