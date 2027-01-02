#pragma once

#include <cstdint>

namespace derivean::terrain::spatialLayout {

// 2D Morton / Z-order curve bit-interleaving constants (Morton 1966; Raman & Wise 2008).
inline constexpr std::uint32_t morton2DCoordinateBitCount = 16U;
inline constexpr std::uint32_t morton2DMaximumCoordinate = 0x0000FFFFU;
inline constexpr std::uint32_t mortonGrid2DMaximumSideDimension = 32768U;
inline constexpr std::uint32_t morton2DCoordinateXMask = 0x55555555U;
inline constexpr std::uint32_t morton2DCoordinateYMask = 0xAAAAAAAAU;

// 3D Morton / Z-order curve bit-interleaving constants (10 bits per axis -> 30-bit Z-order index).
inline constexpr std::uint32_t morton3DCoordinateBitCount = 10U;
inline constexpr std::uint32_t morton3DMaximumCoordinate = 0x000003FFU;
inline constexpr std::uint32_t morton3DCoordinateXMask = 0x09249249U;
inline constexpr std::uint32_t morton3DCoordinateYMask = 0x12492492U;
inline constexpr std::uint32_t morton3DCoordinateZMask = 0x24924924U;
inline constexpr std::uint32_t morton3DValidBitsMask = 0x3FFFFFFFU;

// 8x8 tiled 2D cache-friendly layout constants (64 cells per tile).
inline constexpr std::uint32_t tiledGrid2DTileDimensionShift = 3U;
inline constexpr std::uint32_t tiledGrid2DTileDimension = 1U << tiledGrid2DTileDimensionShift;
inline constexpr std::uint32_t tiledGrid2DTileCoordinateMask = tiledGrid2DTileDimension - 1U;
inline constexpr std::uint32_t tiledGrid2DCellsPerTileShift = 6U;
inline constexpr std::uint32_t tiledGrid2DCellsPerTile = 1U << tiledGrid2DCellsPerTileShift;
inline constexpr std::uint32_t tiledGrid2DIntraTileCellMask = tiledGrid2DCellsPerTile - 1U;

// 4x4x4 and 8x8x8 3D micro-brick constants for hybrid Morton-tiled 3D spatial layouts.
inline constexpr std::uint32_t mortonBrick4DimensionShift = 2U;
inline constexpr std::uint32_t mortonBrick4Dimension = 1U << mortonBrick4DimensionShift;
inline constexpr std::uint32_t mortonBrick4CoordinateMask = mortonBrick4Dimension - 1U;
inline constexpr std::uint32_t mortonBrick4CellsPerBrickShift = 6U;
inline constexpr std::uint32_t mortonBrick4CellsPerBrick = 1U << mortonBrick4CellsPerBrickShift;
inline constexpr std::uint32_t mortonBrick8DimensionShift = 3U;
inline constexpr std::uint32_t mortonBrick8Dimension = 1U << mortonBrick8DimensionShift;
inline constexpr std::uint32_t mortonBrick8CoordinateMask = mortonBrick8Dimension - 1U;
inline constexpr std::uint32_t mortonBrick8CellsPerBrickShift = 9U;
inline constexpr std::uint32_t mortonBrick8CellsPerBrick = 1U << mortonBrick8CellsPerBrickShift;

static_assert((morton2DCoordinateXMask & morton2DCoordinateYMask) == 0U);
static_assert((morton2DCoordinateXMask | morton2DCoordinateYMask) == 0xFFFFFFFFU);
static_assert((morton3DCoordinateXMask & morton3DCoordinateYMask) == 0U);
static_assert((morton3DCoordinateXMask & morton3DCoordinateZMask) == 0U);
static_assert((morton3DCoordinateYMask & morton3DCoordinateZMask) == 0U);
static_assert((morton3DCoordinateXMask | morton3DCoordinateYMask | morton3DCoordinateZMask) == morton3DValidBitsMask);
static_assert(tiledGrid2DTileDimension == 8U && tiledGrid2DCellsPerTile == 64U);
static_assert(mortonBrick4Dimension == 4U && mortonBrick4CellsPerBrick == 64U);
static_assert(mortonBrick8Dimension == 8U && mortonBrick8CellsPerBrick == 512U);

} // namespace derivean::terrain::spatialLayout
