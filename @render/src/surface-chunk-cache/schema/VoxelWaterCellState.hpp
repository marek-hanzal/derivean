#pragma once

#include <cstdint>

namespace derivean::render::world {

// Quantized solid-bed and liquid-water cell state on the 18x18 padded finest-LOD voxel grid.
struct VoxelWaterCellState {
    std::int32_t solidTopLayer = 0;
    std::int32_t waterTopLayer = 0;
    float breakingFoamFraction = 0.0f;
    float shallowWaterWaveExposureFraction = 1.0f;
    float opticalDepthHintMeters = 0.0f;
    float packedAttributes = 0.0f;
    bool isLiquidWater = false;
    bool isMorphOnlyShorelineWater = false;
    bool isSolidObstacle = false;
};

} // namespace derivean::render::world
