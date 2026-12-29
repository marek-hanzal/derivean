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

// CPU-built per-tile 17x17 FluidChannel meshlet ready for GPU arena upload (zero geometry when passKind == Empty).
struct CompiledArchetypeFluidTile {
    ArchetypeFluidTileKey key{};
    ArchetypeFluidPassKind passKind = ArchetypeFluidPassKind::Empty;
    std::vector<ArchetypeFluidGpuVertex> vertices;
    std::vector<std::uint16_t> paddedIndices;
    std::uint32_t triangleIndexCount = 0U;
    float maximumMeltFraction = 0.0f;
    float minimumIceCoverFraction = 0.0f;
    bool hasFluid = false;
};

} // namespace derivean::render::archetypeFluid
