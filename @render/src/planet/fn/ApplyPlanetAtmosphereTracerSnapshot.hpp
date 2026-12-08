#pragma once

#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "planet/type/PlanetState.hpp"

#include <cstddef>
#include <span>

namespace derivean::render::simulation {

// Unpacks all 16 per-cell 2-layer atmospheric tracer fields losslessly from GPU double-single
// storage into PlanetState so snapshot/save-load round-trips bit-for-bit (#385).
void applyPlanetAtmosphereTracerSnapshotToPlanetState(
    derivean::simulation::planet::PlanetState& livePlanet,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> tracerSnapshot,
    std::size_t cellCount
);

} // namespace derivean::render::simulation
