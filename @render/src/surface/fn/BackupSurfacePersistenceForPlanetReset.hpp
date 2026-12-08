#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

PlanetResetPersistenceBackup capturePlanetResetPersistenceBackup(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept;

void restorePlanetResetPersistenceBackup(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* targetWorldState
) noexcept;

} // namespace derivean::render::simulation
