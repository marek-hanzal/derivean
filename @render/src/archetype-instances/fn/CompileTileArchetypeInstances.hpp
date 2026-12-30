#pragma once

#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>
#include <span>

namespace derivean::render::archetypeInstances {

// Minimal index/vertex sub-draw descriptor for seating near-field instances onto compiled 3D Dual Contouring tiles.
struct VolumetricSupportSubDrawRange {
    std::uint32_t localFirstVertex = 0U;
    std::uint32_t localFirstIndex = 0U;
    std::uint32_t triangleIndexCount = 0U;
};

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

// Evaluates Layer 4 micro-clutter on near-field 3D Dual Contouring tiles (LOD 0..1), seats each instance onto the
// highest upward-facing compiled surface triangle at its chart position, and packs 64-byte GPU records by category.
void compileVolumetricTileArchetypeInstances(
    std::int32_t tileWestMeters, std::int32_t tileNorthMeters, std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::span<const world::VolumetricTerrainGpuVertex> volumetricVertices,
    std::span<const std::uint16_t> volumetricPaddedIndices,
    std::span<const VolumetricSupportSubDrawRange> volumetricSubDraws, CompiledTileArchetypeInstances& compiledOut);

// Packs explicit world-space ArchetypeInstanceRecord entries into chart-space 64-byte GPU records bucketed by category
// (used by both tile compilation and deterministic contract/visual verification of all 6 categories 1U..6U).
void packExplicitArchetypeInstanceRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> sourceRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    CompiledTileArchetypeInstances& compiledOut);

} // namespace derivean::render::archetypeInstances
