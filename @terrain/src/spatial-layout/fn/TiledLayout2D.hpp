#pragma once

#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/schema/SpatialCoordinates2D.hpp"

#include <cstdint>

namespace derivean::terrain::spatialLayout {

[[nodiscard]] constexpr std::uint32_t computeTiledGrid2DTileCount(std::uint32_t dimension) noexcept {
    return (dimension + tiledGrid2DTileCoordinateMask) >> tiledGrid2DTileDimensionShift;
}

[[nodiscard]] constexpr std::uint32_t computeTiledGrid2DCapacity(std::uint32_t dimensionX,
                                                                 std::uint32_t dimensionY) noexcept {
    return computeTiledGrid2DTileCount(dimensionX) * computeTiledGrid2DTileCount(dimensionY) * tiledGrid2DCellsPerTile;
}

[[nodiscard]] constexpr std::uint32_t encodeIntraTileLinearOffset2D(std::uint32_t coordinateX,
                                                                    std::uint32_t coordinateY) noexcept {
    return ((coordinateY & tiledGrid2DTileCoordinateMask) << tiledGrid2DTileDimensionShift) |
           (coordinateX & tiledGrid2DTileCoordinateMask);
}

// Encodes (coordinateX, coordinateY) into an 8x8 tile-major index with stride-1 linear intra-tile rows (64 cells/tile).
// Row bands of 8 rows occupy contiguous tile-row memory ranges, eliminating cross-thread false sharing for parallel
// row-band writers while keeping 8-row vertical neighbor strides inside L1 cache lines.
[[nodiscard]] constexpr std::uint32_t encodeTiledIndex2D(std::uint32_t coordinateX, std::uint32_t coordinateY,
                                                         std::uint32_t tileStrideX) noexcept {
    const std::uint32_t tileIndex =
        (coordinateY >> tiledGrid2DTileDimensionShift) * tileStrideX + (coordinateX >> tiledGrid2DTileDimensionShift);
    return (tileIndex << tiledGrid2DCellsPerTileShift) | encodeIntraTileLinearOffset2D(coordinateX, coordinateY);
}

[[nodiscard]] constexpr std::uint32_t encodeTiledRowBase2D(std::uint32_t coordinateY,
                                                           std::uint32_t tileStrideX) noexcept {
    const std::uint32_t tileRowOffset = ((coordinateY >> tiledGrid2DTileDimensionShift) * tileStrideX)
                                        << tiledGrid2DCellsPerTileShift;
    const std::uint32_t intraTileRowOffset = (coordinateY & tiledGrid2DTileCoordinateMask)
                                             << tiledGrid2DTileDimensionShift;
    return tileRowOffset | intraTileRowOffset;
}

[[nodiscard]] constexpr std::uint32_t combineTiledRowBaseAndColumn2D(std::uint32_t encodedRowBase,
                                                                     std::uint32_t coordinateX) noexcept {
    const std::uint32_t tileColumnOffset = (coordinateX >> tiledGrid2DTileDimensionShift)
                                           << tiledGrid2DCellsPerTileShift;
    return (encodedRowBase + tileColumnOffset) | (coordinateX & tiledGrid2DTileCoordinateMask);
}

[[nodiscard]] constexpr SpatialCoordinates2D decodeTiledIndex2D(std::uint32_t tiledIndex,
                                                                std::uint32_t tileStrideX) noexcept {
    const std::uint32_t tileIndex = tiledIndex >> tiledGrid2DCellsPerTileShift;
    const std::uint32_t tileCoordinateY = tileIndex / tileStrideX;
    const std::uint32_t tileCoordinateX = tileIndex % tileStrideX;
    const std::uint32_t intraTileCell = tiledIndex & tiledGrid2DIntraTileCellMask;
    return SpatialCoordinates2D{
        .coordinateX =
            (tileCoordinateX << tiledGrid2DTileDimensionShift) | (intraTileCell & tiledGrid2DTileCoordinateMask),
        .coordinateY =
            (tileCoordinateY << tiledGrid2DTileDimensionShift) | (intraTileCell >> tiledGrid2DTileDimensionShift),
    };
}

// Hybrid Morton-Tiled 2D layout: 8x8 linear micro-tiles arranged along a 2D Morton (Z-order) curve across macro-tiles.
// Combines recursive L1/L2/L3 Z-order locality across tiles with stride-1 contiguous SIMD intra-tile X rows and zero
// per-cell bit-dilation overhead inside inner tile loops.
[[nodiscard]] constexpr std::uint32_t encodeMortonTiledIndex2D(std::uint32_t coordinateX,
                                                               std::uint32_t coordinateY) noexcept {
    const std::uint32_t mortonTileIndex =
        encodeMorton2D(coordinateX >> tiledGrid2DTileDimensionShift, coordinateY >> tiledGrid2DTileDimensionShift);
    return (mortonTileIndex << tiledGrid2DCellsPerTileShift) | encodeIntraTileLinearOffset2D(coordinateX, coordinateY);
}

[[nodiscard]] constexpr SpatialCoordinates2D decodeMortonTiledIndex2D(std::uint32_t mortonTiledIndex) noexcept {
    const SpatialCoordinates2D tileCoordinates = decodeMorton2D(mortonTiledIndex >> tiledGrid2DCellsPerTileShift);
    const std::uint32_t intraTileCell = mortonTiledIndex & tiledGrid2DIntraTileCellMask;
    return SpatialCoordinates2D{
        .coordinateX = (tileCoordinates.coordinateX << tiledGrid2DTileDimensionShift) |
                       (intraTileCell & tiledGrid2DTileCoordinateMask),
        .coordinateY = (tileCoordinates.coordinateY << tiledGrid2DTileDimensionShift) |
                       (intraTileCell >> tiledGrid2DTileDimensionShift),
    };
}

} // namespace derivean::terrain::spatialLayout
