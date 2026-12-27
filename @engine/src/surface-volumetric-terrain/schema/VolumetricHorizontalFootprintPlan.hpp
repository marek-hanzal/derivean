#pragma once

#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain {

struct VolumetricHorizontalFootprintPlan {
    std::int64_t minimumSlabIndex = 0;
    std::int64_t maximumSlabIndex = -1;
    bool hasWater = false;
    bool hasConsolidatedSeaIce = false;
    bool hasPlanetaryConsolidatedSeaIce = false;
    bool allProbesAbyssalWater = false;
    bool valid = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
