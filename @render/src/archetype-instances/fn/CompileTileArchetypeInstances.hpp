#pragma once

#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"

#include <cstdint>
#include <span>

namespace derivean::render::archetypeInstances {

// Evaluates Layer 4 micro-clutter on near-field tiles (0..120 m, self-gated by ArchetypeLodContext with zero
// archetype-specific branches), seats each emitted instance onto the unified ColumnContextClipmap surface support,
// and packs 64-byte GPU records bucketed by category.
void compileClipmapTileArchetypeInstances(std::int32_t tileWestMeters, std::int32_t tileNorthMeters,
                                          std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
                                          const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceRelief& relief,
                                          double planetRadiusMeters,
                                          const sparseSdf::ColumnContextClipmapState& columnContextClipmap,
                                          CompiledTileArchetypeInstances& compiledOut);

// Packs explicit world-space ArchetypeInstanceRecord entries into chart-space 64-byte GPU records bucketed by category
// (used by both tile compilation and deterministic contract/visual verification of all 6 categories 1U..6U).
void packExplicitArchetypeInstanceRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> sourceRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    CompiledTileArchetypeInstances& compiledOut);

} // namespace derivean::render::archetypeInstances
