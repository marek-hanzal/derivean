#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Diffs two StratifiedMatterVolume snapshots in parallel (1T == NT deterministic) to identify only
// columns whose geometry, material state, or pore saturation changed, producing exact 3D AABB bounds
// and deduplicated dirty sparse-SDF and Jolt collision tile coordinates.
[[nodiscard]] StratifiedDirtyRegionMask buildStratifiedDirtyRegionMask(
    const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
    const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
    std::uint32_t volumetricBrickEdgeMeters = defaultDirtyVolumetricBrickEdgeMeters,
    std::uint32_t collisionTileEdgeMeters = defaultDirtyCollisionTileEdgeMeters, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::stratifiedDaytimeCoupling
