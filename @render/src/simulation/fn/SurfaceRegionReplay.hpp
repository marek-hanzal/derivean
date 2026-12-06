#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Executes up to maxReplayEvents on commandBuffer without blocking fences, interleaving any
// recorded shifts at their exact committed event indices, and publishes SurfaceVoxels when caught up.
void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maxReplayEvents
);

// Either completes immediately (0 pending events), executes 1 bounded batch if <= frame budget,
// or activates multi-frame non-blocking replay on the Orbital Globe until caught up.
void queueOrCompleteSurfaceReplay(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& initialReplayAnchor,
    const SurfaceAnchorInteriorColumn& initialReplayInteriorColumn,
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay
);

} // namespace derivean::render::simulation
