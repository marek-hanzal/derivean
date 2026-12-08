#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

struct GpuSimulationResources;
struct SurfaceRegionPersistenceState;
class ReplayFenceTimingObserver;

// Release unowned submission fences after completion and SDL's command-buffer cleanup.
void retireCompletedSubmissionFences(GpuSimulationResources& resources, bool waitForAll) noexcept;

void enqueueOrReleaseRetiredSubmissionFence(
    GpuSimulationResources& resources,
    SDL_GPUFence* retiredFence
) noexcept;

void harvestCompletedReplayTimingSubmissions(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    bool waitForCompletion
) noexcept;

// Drop the planet's ownership after the GPU copy has finished. The last owner queues retirement.
void retirePlanetReadbackFence(GpuSimulationResources& resources) noexcept;

bool isSubmissionFenceReferenced(const GpuSimulationResources& resources, SDL_GPUFence* fence) noexcept;
void retireOrbitalTimeJumpFence(GpuSimulationResources& resources, bool waitForCompletion) noexcept;

} // namespace derivean::render::simulation
