#pragma once

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::terrainTileManager {

inline constexpr double volumetricBandMaximumDistanceMeters =
    engine::threeBandTerrain::canonicalBandAMaximumDistanceMeters;
inline constexpr double surfaceMeshletMaximumDistanceMeters =
    engine::threeBandTerrain::canonicalBandBMaximumDistanceMeters;
inline constexpr double bandHysteresisPromoteScale = engine::threeBandTerrain::canonicalBandHysteresisPromoteScale;
inline constexpr double bandHysteresisDemoteScale = engine::threeBandTerrain::canonicalBandHysteresisDemoteScale;

inline constexpr std::int32_t volumetricMinimumTileEdgeMeters =
    static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
inline constexpr std::int32_t volumetricMaximumTileEdgeMeters =
    static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMaximumBrickEdgeMeters);
inline constexpr std::int32_t meshletMinimumTileEdgeMeters =
    static_cast<std::int32_t>(world::bandBMinimumChunkEdgeMeters);
inline constexpr std::int32_t meshletMaximumTileEdgeMeters =
    static_cast<std::int32_t>(world::bandBMaximumChunkEdgeMeters);

inline constexpr std::uint32_t terrainTileWarmupBuildBudgetPerFrame = 48U;
inline constexpr std::uint32_t terrainTileSteadyBuildBudgetPerFrame = 32U;
inline constexpr std::size_t terrainTileMaximumCachedCount = 4'096U;
inline constexpr std::size_t terrainTileMaximumTrackedRepresentationEntries = 8'192U;

inline constexpr std::uint32_t volumetricSolidInitialVertexCapacity = 1'048'576U;
inline constexpr std::uint32_t volumetricSolidMaximumVertexCapacity = 4'194'304U;
inline constexpr std::uint32_t volumetricSolidInitialIndexCapacity = 4'194'304U;
inline constexpr std::uint32_t volumetricSolidMaximumIndexCapacity = 16'777'216U;
inline constexpr std::size_t volumetricSolidMaximumResidentTiles = 4'096U;

inline constexpr std::uint32_t meshletSolidInitialVertexCapacity = 524'288U;
inline constexpr std::uint32_t meshletSolidMaximumVertexCapacity = 4'194'304U;
inline constexpr std::uint32_t meshletSolidInitialIndexCapacity = 2'097'152U;
inline constexpr std::uint32_t meshletSolidMaximumIndexCapacity = 16'777'216U;
inline constexpr std::uint32_t meshletSolidInitialShellBlockCapacity = 1'024U;
inline constexpr std::uint32_t meshletSolidMaximumShellBlockCapacity = 4'096U;
inline constexpr std::size_t meshletSolidMaximumResidentTiles = 2'048U;
inline constexpr std::uint32_t meshletInvalidShellBlockIndex = 0xFFFFFFFFU;

inline constexpr std::uint32_t fluidInitialVertexCapacity = 524'288U;
inline constexpr std::uint32_t fluidMaximumVertexCapacity = 2'097'152U;
inline constexpr std::size_t fluidMaximumResidentTiles = 4'096U;

inline constexpr double defaultTerrainTileUploadBudgetMilliseconds =
    world::maximumProgressiveSurfaceGpuUploadMilliseconds;
inline constexpr std::size_t progressiveTerrainTileUploadByteCap = 1'536U * 1024U;
inline constexpr double arenaCompactionRetainedCapacityFraction = 0.65;

inline constexpr int maximumFallbackDescendantDepth = 2;
inline constexpr int maximumFallbackAncestorLevels = 4;

} // namespace derivean::render::terrainTileManager
