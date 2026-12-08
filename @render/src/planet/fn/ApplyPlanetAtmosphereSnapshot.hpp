#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "planet/type/PlanetState.hpp"

#include <cstddef>
#include <span>

namespace derivean::render::simulation {

// Unpacks authoritative per-cell GPU atmosphere state (48-bit double-single pairs recombined into
// FP64) onto PlanetState for readback, diagnostics, and future tracer/rendering inspection (#383).
void applyPlanetAtmosphereSnapshotToPlanetState(
    derivean::simulation::planet::PlanetState& livePlanet,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    std::size_t cellCount
);

} // namespace derivean::render::simulation
