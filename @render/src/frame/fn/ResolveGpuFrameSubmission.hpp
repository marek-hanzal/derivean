#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include "simulation/service/ReplayFenceTimingObserver.hpp"

namespace derivean::render::simulation {

void resolveGpuFrameSubmissionFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState
) noexcept;

void trackSubmittedFence(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState = nullptr
) noexcept;

} // namespace derivean::render::simulation
