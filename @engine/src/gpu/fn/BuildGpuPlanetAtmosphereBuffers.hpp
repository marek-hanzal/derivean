#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "planet/type/PlanetState.hpp"

#include <vector>

namespace derivean::engine::gpu {

// Packs initial or reset per-cell 2-layer atmosphere state from PlanetState into 16-byte-aligned
// 48-bit double-single GPU storage records matching GpuPlanetAtmosphereCellState (128 B).
std::vector<GpuPlanetAtmosphereCellState> buildGpuPlanetInitialAtmosphereCellStates(
    const simulation::planet::PlanetState& planetState
);

} // namespace derivean::engine::gpu
