#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Executes substepped 4-domain surface shallow-continuum finite-volume steps + f-plane Coriolis followed by V-cycle coupling,
// validated directly against the compiled SurfaceStep Pass DAG.
void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept;

// Executes one complete production SurfaceStep directly from the validated compiled SurfaceStep Pass DAG:
// continuum substeps + equilibration + rheology -> two-way coupling + reflux + equilibrations ->
// synchronous radiative/solar/geothermal + anchor interior + equilibrations (#136).
void dispatchSurfaceStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
