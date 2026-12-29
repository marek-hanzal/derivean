#pragma once

#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"

namespace derivean::render::archetypeFluid {

// Samples a 17x17 chart tile through terrainArchetypes::evaluateArchetypeHierarchy (FluidChannel) and builds a
// crack-free 2:1 edge-stitched GPU meshlet. Returns passKind == Empty (zero geometry) when no node carries fluid.
[[nodiscard]] CompiledArchetypeFluidTile buildArchetypeFluidTile(
    const ArchetypeFluidTileKey& tileKey, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const engine::terrainArchetypes::ArchetypeDebugSettings& debugSettings = {});

} // namespace derivean::render::archetypeFluid
