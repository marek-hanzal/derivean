#pragma once

#include "globe-tiles/schema/GlobeTileKey.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::world {

// CPU-baked 128x128 tile payload staged on the background worker for non-blocking GPU atlas upload.
struct BakedGlobeTileData {
    GlobeTileKey key{};
    std::uint64_t sourceRevision = 0U;
    float baseElevationMeters = 0.0f;
    float texelSpacingMeters = 1.0f;
    // 128 * 128 * 4 bytes: RGB = sqrt(linearMatteAlbedoRgb), A = dryLandMask (255 dry land, 0 ocean/sea-ice).
    std::vector<std::uint8_t> albedoAndDryLandMaskRgba8;
    // 128 * 128 * 4 IEEE-754 binary16 values: R = surfaceElevationDeltaMeters, G = bedrockElevationDeltaMeters,
    // B = skinTemperatureKelvin, A = liquidWaterMask (1 open water, 0 dry land or solid sea-ice).
    std::vector<std::uint16_t> elevationThermalWaterHalf4;
};

} // namespace derivean::render::world
