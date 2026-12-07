#pragma once

#include "pipeline/type/CompiledSimulationGraph.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::simulation {

// High-precision split-clock surface radiative cooling + solar insolation + deep-interior geothermal
// dispatch executing strictly from the validated compiled Pass DAG (#132, #136).
// Returns the bitmask of active SimulationPassIdentifier passes executed.
std::uint64_t dispatchSurfaceRadiativeCoolingPassWithClock(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::CompiledSimulationGraph* explicitSurfaceGraph = nullptr
) noexcept;

} // namespace derivean::render::simulation
