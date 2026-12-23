#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Accumulates pure continuous liquid water surface heights on the 19x19 padded corner grid and water optical
// attributes on the 17x17 interior vertex grid before baking a 165-word Pass 2 translucent water record.
struct TranslucentWaterChunkGrid {
    static constexpr std::size_t paddedCornerCount =
        heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide;
    static constexpr std::size_t interiorVertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;

    std::array<float, paddedCornerCount + 3U> waterSurfaceElevationsMeters{};
    std::array<std::uint8_t, paddedCornerCount> cornerHasWater{};
    std::array<std::uint8_t, paddedCornerCount> cornerHasKnownWaterElevation{};
    // 0 = outside sea-ice zone / dry, 1 = open water inside sea-ice zone, 2 = floating sea ice.
    std::array<std::uint8_t, paddedCornerCount> cornerSeaIceClass{};
    // 1 when a dry rock or floating sea-ice corner rises strictly above the local liquid waterline (> 0.15 m).
    std::array<std::uint8_t, paddedCornerCount> cornerSolidAboveWater{};
    std::array<std::uint8_t, interiorVertexCount> interiorCellWaterPresence{};
    std::array<float, interiorVertexCount> breakingFoamFractions{};
    std::array<float, interiorVertexCount> waveExposureFractions{};
    std::array<float, interiorVertexCount> opticalDepthHintsMeters{};
    double wetElevationSumMeters = 0.0;
    std::uint32_t wetElevationSampleCount = 0U;
    bool anyInteriorWater = false;
    bool anySeaIceCorner = false;
    bool hasCustomWaveExposure = false;
};

} // namespace derivean::render::world
