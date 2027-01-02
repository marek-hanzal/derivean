#pragma once

#include <cstdint>

namespace derivean::render::virtualTerrainTexturing {

// Clipmap Sparse Virtual Terrain Texturing (SVT) constants matching VirtualTerrainTexturingShared.slang.
// References: Barrett (GDC 2008); Mittring (SIGGRAPH 2008); van Waveren (SIGGRAPH 2009 / id Tech 5 MegaTexture);
// Mayer (2010) (docs/credits.md).
inline constexpr std::uint32_t virtualTerrainClipmapLevelCount = 12U;
inline constexpr std::uint32_t virtualTerrainPagesPerClipmapSide = 16U;
inline constexpr std::uint32_t virtualTerrainPagesPerClipmapLevel =
    virtualTerrainPagesPerClipmapSide * virtualTerrainPagesPerClipmapSide;
inline constexpr std::uint32_t virtualTerrainTotalVirtualPageCount =
    virtualTerrainClipmapLevelCount * virtualTerrainPagesPerClipmapLevel;

inline constexpr std::uint32_t virtualTerrainPageResolutionTexels = 128U;
inline constexpr std::uint32_t virtualTerrainPageBorderTexels = 4U;
inline constexpr std::uint32_t virtualTerrainPageInnerTexels =
    virtualTerrainPageResolutionTexels - 2U * virtualTerrainPageBorderTexels;

// Two RGBA8_UNORM 3584x2048 physical atlases (28x16 = 448 physical 128x128 pages) = 56.00 MiB (total <= 64 MiB).
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasColumns = 28U;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasRows = 16U;
inline constexpr std::uint32_t virtualTerrainPhysicalPoolPageCount =
    virtualTerrainPhysicalAtlasColumns * virtualTerrainPhysicalAtlasRows;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasWidthTexels =
    virtualTerrainPhysicalAtlasColumns * virtualTerrainPageResolutionTexels;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasHeightTexels =
    virtualTerrainPhysicalAtlasRows * virtualTerrainPageResolutionTexels;

// Level 0 texel = 0.02 m (2.4 m usable page, +-19.2 m) scaling 2x per level to Level 11 = 40.96 m (+-39.32 km).
inline constexpr float virtualTerrainLevelZeroTexelSizeMeters = 0.02f;
inline constexpr float virtualTerrainLevelZeroPageSizeMeters =
    virtualTerrainLevelZeroTexelSizeMeters * static_cast<float>(virtualTerrainPageInnerTexels);

inline constexpr float virtualTerrainFarFadeStartMeters = 32000.0f;
inline constexpr float virtualTerrainFarFadeEndMeters = 38000.0f;

inline constexpr std::uint32_t virtualTerrainMaximumDirtyPagesPerFrame = 256U;
inline constexpr std::uint32_t virtualTerrainProgressiveDirtyPageBudget = 24U;
inline constexpr std::uint32_t virtualTerrainMaximumInvalidationRegions = 8U;
inline constexpr std::uint32_t virtualTerrainMarkPixelStride = 4U;

inline constexpr std::uint32_t virtualTerrainCounterWordCount = 16U;
inline constexpr std::uint32_t virtualTerrainBakeIndirectDispatchByteOffset = 8U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualTerrainTelemetryRingSlotCount = 3U;

inline constexpr std::uint32_t virtualTerrainPrepareThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualTerrainMarkThreadGroupSize = 8U;
inline constexpr std::uint32_t virtualTerrainAllocateThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualTerrainBakeThreadGroupSize = 8U;

inline constexpr float virtualTerrainThermalInvalidationDeltaKelvin = 0.5f;
inline constexpr float virtualTerrainMoistureInvalidationDelta = 0.01f;

} // namespace derivean::render::virtualTerrainTexturing
