#pragma once

#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::render::terrainTileManager {

// Unified 64x64 (65x65 vertex) CDLOD geomorphing quadtree constants covering 0 m .. 524+ km planetary horizon.
inline constexpr std::uint32_t cdlodTileCellsPerSide = 64U;
inline constexpr std::uint32_t cdlodTileGridPointsPerSide = cdlodTileCellsPerSide + 1U;
inline constexpr std::uint32_t cdlodTileMacroCellsPerSide = cdlodTileCellsPerSide / 2U;
inline constexpr std::uint32_t cdlodTileVertexCount = cdlodTileGridPointsPerSide * cdlodTileGridPointsPerSide;
inline constexpr std::uint32_t cdlodTileMaximumTriangles = cdlodTileMacroCellsPerSide * cdlodTileMacroCellsPerSide * 8U;
inline constexpr std::uint32_t cdlodTileMaximumIndexCount = cdlodTileMaximumTriangles * 3U;
inline constexpr std::uint32_t cdlodCoarseEdgeVariantCount = 16U;

static_assert(cdlodTileCellsPerSide == 64U);
static_assert(cdlodTileGridPointsPerSide == 65U);
static_assert(cdlodTileVertexCount == 4'225U);
static_assert(cdlodTileVertexCount < 65'535U);
static_assert(cdlodTileMaximumTriangles == 8'192U);
static_assert(cdlodTileMaximumIndexCount == 24'576U);

// Generous wide LOD rings: LOD 0 = 16 m (0.25 m spacing, 0..128 m) through LOD 14 = 262,144 m (4,096 m spacing, 524+
// km).
inline constexpr std::int32_t cdlodBaseTileEdgeMeters = 16;
inline constexpr std::int32_t cdlodMaximumTileEdgeMeters = 262'144;
inline constexpr std::int32_t cdlodRootHalfExtentMeters = 1'048'576;
inline constexpr std::uint32_t cdlodMaximumLodLevel = 14U;
inline constexpr double cdlodSplitRadiusEdgeMultiplier = 8.0;
inline constexpr double cdlodMergeHysteresisScale = 1.25;
inline constexpr double cdlodMorphStartFraction = 0.65;
inline constexpr double cdlodMorphEndFraction = 0.95;

// Near-field 3D Dual Contouring hybrid gate: strictly LOD 0..1 (edge <= 32 m, 0..256 m) where active overhangs exist.
inline constexpr std::uint32_t cdlodMaximumVolumetricHybridLodLevel = 1U;
inline constexpr std::int32_t cdlodMaximumVolumetricHybridEdgeMeters = 32;
inline constexpr float cdlodVolumetricOverhangAmplitudeThresholdMeters = 0.20f;
inline constexpr double cdlodShadowCasterCutoffRadiusMeters = 256.0;
inline constexpr double cdlodFarShadowCasterCutoffRadiusMeters = 4'800.0;
inline constexpr std::int32_t cdlodShadowCasterMaximumEdgeMeters = 2'048;
inline constexpr double cdlodQuadtreeTeleportResetMeters = 1'024.0;

[[nodiscard]] constexpr std::uint32_t computeCdlodLodLevelForEdgeMeters(std::int32_t edgeMeters) noexcept {
    if (edgeMeters <= cdlodBaseTileEdgeMeters) {
        return 0U;
    }
    const auto ratio = static_cast<std::uint32_t>(edgeMeters / cdlodBaseTileEdgeMeters);
    return static_cast<std::uint32_t>(std::bit_width(ratio) - 1);
}

[[nodiscard]] constexpr double computeCdlodSplitRadiusMeters(std::int32_t childEdgeMeters) noexcept {
    return cdlodSplitRadiusEdgeMultiplier * static_cast<double>(childEdgeMeters);
}

// CPU cache and progressive frame build/upload budgets sized for responsive 64x64 CDLOD streaming.
inline constexpr std::uint32_t terrainTileWarmupBuildBudgetPerFrame = 64U;
inline constexpr std::uint32_t terrainTileSteadyBuildBudgetPerFrame = 32U;
inline constexpr std::size_t terrainTileMaximumCachedCount = 2'048U;

// O(1) fixed-slot free-list GPU arena capacities (CDLOD 4,225 verts/slot, Fluid 1,217 verts/slot) + coalesced
// free-range VolumetricDualContouring arena + shared <= 4 MiB upload staging buffer.
inline constexpr std::uint32_t cdlodSolidInitialSlotCapacity = 256U;
inline constexpr std::uint32_t cdlodSolidSlotGrowthStep = 256U;
inline constexpr std::size_t cdlodSolidMaximumResidentTiles = 2'048U;
inline constexpr std::uint32_t cdlodSolidInitialVertexCapacity = cdlodSolidInitialSlotCapacity * cdlodTileVertexCount;
inline constexpr std::uint32_t cdlodSolidMaximumVertexCapacity =
    static_cast<std::uint32_t>(cdlodSolidMaximumResidentTiles) * cdlodTileVertexCount;

inline constexpr std::uint32_t volumetricSolidInitialVertexCapacity = 131'072U;
inline constexpr std::uint32_t volumetricSolidMaximumVertexCapacity = 4'194'304U;
inline constexpr std::uint32_t volumetricSolidInitialIndexCapacity = 524'288U;
inline constexpr std::uint32_t volumetricSolidMaximumIndexCapacity = 16'777'216U;
inline constexpr std::size_t volumetricSolidMaximumResidentTiles = 1'024U;

inline constexpr std::uint32_t fluidInitialSlotCapacity = 64U;
inline constexpr std::uint32_t fluidSlotGrowthStep = 128U;
inline constexpr std::size_t fluidMaximumResidentTiles = 2'048U;

inline constexpr double defaultTerrainTileUploadBudgetMilliseconds =
    world::maximumProgressiveSurfaceGpuUploadMilliseconds;
inline constexpr std::size_t progressiveTerrainTileUploadByteCap = 4'194'304U;
inline constexpr std::uint32_t maximumSharedTerrainTileTransferBytes = 4'194'304U;

inline constexpr int maximumFallbackDescendantDepth = 2;
inline constexpr int maximumFallbackAncestorLevels = 4;

} // namespace derivean::render::terrainTileManager
