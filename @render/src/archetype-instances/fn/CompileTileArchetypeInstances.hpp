#pragma once

#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>
#include <span>

namespace derivean::render::archetypeInstances {

// Evaluates Layer 4 micro-clutter on near-field CDLOD tiles (LOD 0..1, self-gated by ArchetypeLodContext with zero
// archetype-specific branches), seats each emitted instance onto the exact compiled CDLOD heightfield, and packs
// 64-byte GPU records bucketed by category.
void compileCdlodTileArchetypeInstances(
    std::int32_t tileWestMeters, std::int32_t tileNorthMeters, std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
    std::uint32_t tileCellsPerSide, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    std::span<const engine::terrainArchetypes::WorldArchetypeContext> interiorContexts,
    std::span<const double> haloFineElevations, std::uint32_t haloGridSide, double vertexSpacingMeters,
    CompiledTileArchetypeInstances& compiledOut);

// Packs explicit world-space ArchetypeInstanceRecord entries into chart-space 64-byte GPU records bucketed by category
// (used by both tile compilation and deterministic contract/visual verification of all 6 categories 1U..6U).
void packExplicitArchetypeInstanceRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> sourceRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    CompiledTileArchetypeInstances& compiledOut);

} // namespace derivean::render::archetypeInstances
