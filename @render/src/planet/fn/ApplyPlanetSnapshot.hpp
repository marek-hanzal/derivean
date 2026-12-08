#pragma once

#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "simulation/type/PlanetReadbackMetadata.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <span>

namespace derivean::render::simulation {

// Publishes a complete planet and mantle snapshot with its captured metadata, or leaves worldState untouched (#142).
bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
);

} // namespace derivean::render::simulation
