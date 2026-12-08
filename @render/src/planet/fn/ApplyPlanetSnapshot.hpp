#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "readback/type/PlanetReadbackMetadata.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <span>

namespace derivean::render::simulation {

// Publishes a complete planet, mantle, atmosphere, and atmospheric tracer snapshot with its captured
// metadata, or leaves worldState untouched (#142, #383, #385).
bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> atmosphereTracerSnapshot,
    const PlanetReadbackMetadata& metadata
);

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    const PlanetReadbackMetadata& metadata
);

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
);

} // namespace derivean::render::simulation
