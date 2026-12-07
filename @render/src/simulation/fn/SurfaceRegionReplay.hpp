#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Finalizes a completed multi-frame replay once its final GPU command buffer has been submitted by
// running the authoritative GPU SurfaceProbe.comp shader and switching into SurfaceVoxels (#112).
bool completePendingArrivalProbeIfReady(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept;

// Executes up to maxReplayEvents on commandBuffer without blocking fences, interleaving any
// recorded shifts at their exact committed event indices, and marks arrival probe pending when caught up.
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
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay,
    bool restoreDepartureBoundaryLedger = false
);

} // namespace derivean::render::simulation
