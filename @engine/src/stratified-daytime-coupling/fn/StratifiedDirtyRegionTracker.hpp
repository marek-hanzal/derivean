#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Diffs two StratifiedMatterVolume snapshots in parallel (1T == NT deterministic) to identify only
// columns whose geometry, material state, or pore saturation changed, producing exact 3D AABB bounds
// and deduplicated dirty volumetric brick and Jolt collision tile coordinates.
[[nodiscard]] StratifiedDirtyRegionMask buildStratifiedDirtyRegionMask(
    const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
    const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
    std::uint32_t volumetricBrickEdgeMeters = defaultDirtyVolumetricBrickEdgeMeters,
    std::uint32_t collisionTileEdgeMeters = defaultDirtyCollisionTileEdgeMeters, core::WorkQueue* workQueue = nullptr);

// Converts a StratifiedDirtyRegionMask into sorted, deduplicated VolumetricTerrainBrickKey entries
// (chart frame: east, elevation, south = -north) expanded by ghostApronMeters for watertight seam rebuilds.
[[nodiscard]] std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey> collectOverlappingVolumetricBrickKeys(
    const StratifiedDirtyRegionMask& dirtyMask, std::uint32_t brickEdgeMeters = defaultDirtyVolumetricBrickEdgeMeters,
    double ghostApronMeters = 0.25);

} // namespace derivean::engine::stratifiedDaytimeCoupling
