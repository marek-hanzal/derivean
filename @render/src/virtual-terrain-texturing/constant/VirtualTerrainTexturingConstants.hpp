#pragma once

#include <cstdint>

namespace derivean::render::virtualTerrainTexturing {

// Clipmap Sparse Virtual Terrain Texturing (SVT) constants matching VirtualTerrainTexturingShared.slang.
// References: Barrett (GDC 2008); Mittring (SIGGRAPH 2008); van Waveren (SIGGRAPH 2009 / id Tech 5 MegaTexture);
// Mayer (2010); Khronos Data Format Specification v1.3 BC7 / BPTC (docs/credits.md).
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
inline constexpr std::uint32_t virtualTerrainPageBlocksPerSide = virtualTerrainPageResolutionTexels / 4U;
inline constexpr std::uint32_t virtualTerrainPageBlockCount =
    virtualTerrainPageBlocksPerSide * virtualTerrainPageBlocksPerSide;
inline constexpr std::uint32_t virtualTerrainBc7BlockSizeBytes = 16U;
inline constexpr std::uint32_t virtualTerrainCompressedPageBytes =
    virtualTerrainPageBlockCount * virtualTerrainBc7BlockSizeBytes;

// Two 3584x2048 physical atlases (28x16 = 448 physical 128x128 pages):
// BC7_RGBA_UNORM (1 byte/texel) = 14.00 MiB total; uncompressed RGBA8_UNORM fallback = 56.00 MiB total.
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasColumns = 28U;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasRows = 16U;
inline constexpr std::uint32_t virtualTerrainPhysicalPoolPageCount =
    virtualTerrainPhysicalAtlasColumns * virtualTerrainPhysicalAtlasRows;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasWidthTexels =
    virtualTerrainPhysicalAtlasColumns * virtualTerrainPageResolutionTexels;
inline constexpr std::uint32_t virtualTerrainPhysicalAtlasHeightTexels =
    virtualTerrainPhysicalAtlasRows * virtualTerrainPageResolutionTexels;

// Persistent RGBA8 scratch staging atlases for dirty pages awaiting 1-pass GPU BC7 compression (4x2 = 8 pages = 1.00
// MiB).
inline constexpr std::uint32_t virtualTerrainCompressedBatchPageCapacity = 8U;
inline constexpr std::uint32_t virtualTerrainMaximumCompressedUploadCommits = 24U;
inline constexpr std::uint32_t virtualTerrainScratchAtlasColumns = 4U;
inline constexpr std::uint32_t virtualTerrainScratchAtlasRows = 2U;
inline constexpr std::uint32_t virtualTerrainScratchAtlasWidthTexels =
    virtualTerrainScratchAtlasColumns * virtualTerrainPageResolutionTexels;
inline constexpr std::uint32_t virtualTerrainScratchAtlasHeightTexels =
    virtualTerrainScratchAtlasRows * virtualTerrainPageResolutionTexels;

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

inline constexpr std::uint32_t virtualTerrainCounterWordCount = 24U;
inline constexpr std::uint32_t virtualTerrainCompressedJobMetadataWordOffset = 16U;
inline constexpr std::uint32_t virtualTerrainBakeIndirectDispatchByteOffset = 8U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualTerrainCompressIndirectDispatchByteOffset = 12U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualTerrainTelemetryRingSlotCount = 3U;

inline constexpr std::uint32_t virtualTerrainControlFlagFullReset = 1U << 0U;
inline constexpr std::uint32_t virtualTerrainControlFlagCompressedAtlas = 1U << 1U;
inline constexpr std::uint32_t virtualTerrainControlFlagCommitUploadsOnly = 1U << 2U;

// Byte layout inside compressed download transfer buffers (512-byte aligned BC7 block payload).
inline constexpr std::uint32_t virtualTerrainDownloadCountersByteOffset = 0U;
inline constexpr std::uint32_t virtualTerrainDownloadBlocksByteOffset = 512U;
inline constexpr std::uint32_t virtualTerrainCompressedBatchBlocksBytes =
    virtualTerrainCompressedBatchPageCapacity * 2U * virtualTerrainCompressedPageBytes;
inline constexpr std::uint32_t virtualTerrainCompressedDownloadTransferBytes =
    virtualTerrainDownloadBlocksByteOffset + virtualTerrainCompressedBatchBlocksBytes;
inline constexpr std::uint32_t virtualTerrainCompressedUploadTransferBytes =
    virtualTerrainMaximumCompressedUploadCommits * 2U * virtualTerrainCompressedPageBytes;

inline constexpr std::uint32_t virtualTerrainPrepareThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualTerrainMarkThreadGroupSize = 8U;
inline constexpr std::uint32_t virtualTerrainAllocateThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualTerrainBakeThreadGroupSize = 8U;
inline constexpr std::uint32_t virtualTerrainCompressThreadGroupSize = 8U;

inline constexpr float virtualTerrainThermalInvalidationDeltaKelvin = 0.5f;
inline constexpr float virtualTerrainMoistureInvalidationDelta = 0.01f;

} // namespace derivean::render::virtualTerrainTexturing
