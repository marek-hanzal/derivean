#pragma once

#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain {

// Revision tuple invalidating cached 3D volumetric terrain bricks when planet matter, crustal relief, or chart frame
// reanchoring changes.
struct VolumetricTerrainCacheRevision {
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint64_t chartReanchorEpoch = 0U;

    [[nodiscard]] friend bool operator==(const VolumetricTerrainCacheRevision&,
                                         const VolumetricTerrainCacheRevision&) noexcept = default;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
