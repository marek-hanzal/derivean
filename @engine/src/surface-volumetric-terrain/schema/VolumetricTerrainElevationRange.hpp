#pragma once

#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain {

// Inclusive vertical range of brick elevation origins overlapping a horizontal tile's active volumetric shell.
struct VolumetricTerrainElevationRange {
    std::int32_t minimumBrickOriginElevationMeters = 0;
    std::int32_t maximumBrickOriginElevationMeters = 0;
    double minimumEnvelopeElevationMeters = 0.0;
    double maximumEnvelopeElevationMeters = 0.0;
    std::uint32_t activeBrickCount = 0U;
    bool hasActiveBricks = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
