#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceChunkLayerSummary {
    std::uint8_t dominantLithologyFamily = 0U;
    std::uint8_t dominantSoilRegime = 0U;
    std::uint8_t dominantVegetationRegime = 0U;
    float averageGlacialBlueIceShare = 0.0f;
    bool layeredSurfaceEnabled = false;
    bool rockRoofVegetationEnabled = false;
};

} // namespace derivean::render::world
