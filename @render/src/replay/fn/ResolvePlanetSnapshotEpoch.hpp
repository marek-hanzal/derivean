#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

// Resolves (and advances when planet sync changed) the deduplicated planetary vertex snapshot epoch (#107).
std::uint64_t resolveCurrentPlanetSnapshotEpoch(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState
) noexcept;

} // namespace derivean::render::simulation
