#pragma once

#include <cstdint>

namespace derivean::render::world {

// Cached O(1) per-chunk vertical brick slab span and ocean/sea-ice flags invalidated on relief revision or reanchor.
struct VolumetricTerrainChunkPlanEntry {
    std::int64_t minimumSlabIndex = 0;
    std::int64_t maximumSlabIndex = -1;
    std::uint8_t liveOverlayMask = 0U;
    bool hasWater = false;
    bool hasConsolidatedSeaIce = false;
    bool hasPlanetaryConsolidatedSeaIce = false;
    bool allProbesAbyssalWater = false;
    bool valid = false;
};

} // namespace derivean::render::world
