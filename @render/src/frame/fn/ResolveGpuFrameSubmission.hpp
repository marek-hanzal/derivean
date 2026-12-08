#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "replay/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include "replay/service/ReplayFenceTimingObserver.hpp"

namespace derivean::render::simulation {

void resolveGpuFrameSubmissionFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState,
    bool observeOrbitalTimeJumpCompletion = false
) noexcept;

void trackSubmittedFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState = nullptr
) noexcept;

} // namespace derivean::render::simulation
