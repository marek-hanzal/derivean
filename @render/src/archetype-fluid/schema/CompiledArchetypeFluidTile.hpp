#pragma once

#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::archetypeFluid {

enum class ArchetypeFluidPassKind : std::uint8_t {
    Empty = 0U,
    Opaque = 1U,
    Translucent = 2U,
};

// CPU-built per-tile 17x17 FluidChannel vertex meshlet independent of neighbor coarseEdgesMask (zero geometry when
// passKind == Empty; 2:1 seam stitching selects directly from the 16-variant static shared GPU index table).
struct CompiledArchetypeFluidTile {
    ArchetypeFluidTileKey key{};
    ArchetypeFluidPassKind passKind = ArchetypeFluidPassKind::Empty;
    std::vector<ArchetypeFluidGpuVertex> vertices;
    float maximumMeltFraction = 0.0f;
    float minimumIceCoverFraction = 0.0f;
    bool hasFluid = false;
};

} // namespace derivean::render::archetypeFluid
