#pragma once

#include <cstdint>

namespace derivean::render::world {

// Equiangular cubed-sphere quadtree tile atlas geometry and memory budgets (Putman & Lin 2007, docs/credits.md).
// Each 128x128 slice stores 126x126 interior texels plus a 1-texel seamless border on all four edges.
inline constexpr std::uint32_t globeTileCubeFaceCount = 6U;
inline constexpr std::uint32_t globeTileTotalTexelsPerSide = 128U;
inline constexpr std::uint32_t globeTileInnerTexelsPerSide = 126U;
inline constexpr std::uint32_t globeTileBorderTexels = 1U;
inline constexpr std::uint32_t globeTileTexelCountPerSlice = globeTileTotalTexelsPerSide * globeTileTotalTexelsPerSide;

// 6 pinned root slices (level 0) + 250 dynamic least-recently-used slices = 256 slices (48.0 MiB textures).
inline constexpr std::uint32_t globeTileAtlasSliceCapacity = 256U;
inline constexpr std::uint32_t globeTileDynamicSliceStartIndex = globeTileCubeFaceCount;
inline constexpr std::uint32_t globeTileMaximumLevelOfDetail = 12U;
inline constexpr std::uint32_t globeTileMaximumNodes = 2048U;
inline constexpr std::uint32_t globeTileMaximumUploadsPerFrame = 8U;
inline constexpr std::uint32_t globeTileInvalidNodeIndex = 0xFFFFFFFFU;

// Pixel storage footprints: RGBA8 albedo+landMask (64 KiB/slice) and RGBA16F elevation+thermal+water (128 KiB/slice).
inline constexpr std::uint32_t globeTileAlbedoBytesPerTexel = 4U;
inline constexpr std::uint32_t globeTileElevationThermalBytesPerTexel = 8U;
inline constexpr std::uint32_t globeTileAlbedoSliceBytes = globeTileTexelCountPerSlice * globeTileAlbedoBytesPerTexel;
inline constexpr std::uint32_t globeTileElevationThermalSliceBytes =
    globeTileTexelCountPerSlice * globeTileElevationThermalBytesPerTexel;
inline constexpr std::uint32_t globeTileTotalTransferSliceBytes =
    globeTileAlbedoSliceBytes + globeTileElevationThermalSliceBytes;

// Half-float safe magnitude bound for per-tile elevation deltas and skin temperatures.
inline constexpr float globeTileMaximumHalfFloatMagnitude = 60000.0f;

// Level-of-detail selection bias matching GlobeTileAtlas.slang so the visible working set stays inside 250 dynamic
// slices even on high-density displays.
inline constexpr double globeTileScreenSpaceResolutionBias = 1.15;
inline constexpr std::uint32_t globeTileDefaultMaximumDesiredTiles = 210U;

static_assert(globeTileInnerTexelsPerSide + 2U * globeTileBorderTexels == globeTileTotalTexelsPerSide);
static_assert(globeTileAtlasSliceCapacity > globeTileCubeFaceCount);

} // namespace derivean::render::world
