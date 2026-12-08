#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Records the global SCVT planet step and publishes its GPU epoch only after successful recording.
// Sets mutatedCommittedWorkingSlotsOut to true if any working planet/mantle/atmosphere buffer slot
// was written before returning, allowing callers to roll back the whole frame transaction atomically.
bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds,
    bool& mutatedCommittedWorkingSlotsOut
) noexcept;

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept;

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
