#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Commits replay cursors, departure ledger restoration, and surface buffer state recorded onto the
// most recent replay command buffer after SDL_SubmitGPUCommandBufferAndAcquireFence succeeds (#107).
void commitPendingReplaySubmission(SurfaceRegionPersistenceState& persistence) noexcept;

// Rolls back replay cursors, departure ledger restoration, surface buffer index, and domain
// remainders when the command buffer carrying recorded replay work fails submission or is cancelled (#107).
void rollbackPendingReplaySubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState = nullptr
) noexcept;

// Finalizes a completed multi-frame replay once its final GPU command buffer has been committed by
// running the authoritative GPU SurfaceProbe.comp shader and switching into SurfaceVoxels (#112, #107).
bool completePendingArrivalProbeIfReady(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept;

// Updates the smoothed per-physics-event GPU replay duration after a bound replay submission fence completes (#130).
void recordCompletedReplayFrameDuration(
    SurfaceRegionPersistenceState& persistence,
    std::uint32_t physicsEventCount,
    double elapsedMilliseconds
) noexcept;

// Executes up to maximumReplayEvents on commandBuffer without blocking fences, interleaving any
// recorded shifts at their exact committed event indices, and marks arrival probe pending when caught up.
void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumReplayEvents,
    bool isPausedReplayFrame = false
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
    bool restoreDepartureBoundaryLedger = false,
    std::vector<engine::voxel::SurfaceLocalModification> modificationsToReplay = {},
    std::size_t replayBaseShiftCount = 0U
);

} // namespace derivean::render::simulation
