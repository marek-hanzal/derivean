#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// High-precision split-clock surface radiative cooling + solar insolation + deep-interior geothermal
// dispatch preserving exact sub-tick solar azimuth phase after 1 My, 9 My, and 4.5 Gyr+ warps (#132).
void dispatchSurfaceRadiativeCoolingPassWithClock(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
