#pragma once

#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

namespace derivean::render::simulation {

// Samples the authoritative hosting SCVT planet cell's interior thermal column at `anchor` (#93).
SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept;

} // namespace derivean::render::simulation
