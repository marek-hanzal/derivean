#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::terrain::sparseSdf {

// 9x9x9 corner-aligned R16_FLOAT Sparse 3D SDF Brick Pool constants (360 x 360 x 288 = 71.19 MB VRAM).
inline constexpr std::uint32_t sparseSdfBrickCoreCells = 8U;
inline constexpr std::uint32_t sparseSdfBrickAtlasStride = 9U;
inline constexpr std::uint32_t sparseSdfAtlasBricksX = 40U;
inline constexpr std::uint32_t sparseSdfAtlasBricksY = 40U;
inline constexpr std::uint32_t sparseSdfAtlasBricksZ = 32U;
inline constexpr std::uint32_t sparseSdfAtlasWidthTexels = sparseSdfAtlasBricksX * sparseSdfBrickAtlasStride;
inline constexpr std::uint32_t sparseSdfAtlasHeightTexels = sparseSdfAtlasBricksY * sparseSdfBrickAtlasStride;
inline constexpr std::uint32_t sparseSdfAtlasDepthTexels = sparseSdfAtlasBricksZ * sparseSdfBrickAtlasStride;
inline constexpr std::uint32_t sparseSdfTotalBrickSlotCapacity =
    sparseSdfAtlasBricksX * sparseSdfAtlasBricksY * sparseSdfAtlasBricksZ;

// Cascaded 4-ring power-of-two toroidal 3D R32_UINT indirection clipmap packed along Z (64 x 32 x 256 = 2.00 MiB VRAM).
// Power-of-two wrap dimensions enable single-cycle bitwise '&' wrapping on GPU while active window extents stay
// compact.
inline constexpr std::uint32_t sparseSdfRingCount = 4U;
inline constexpr std::uint32_t sparseSdfIndirectionTextureWidth = 64U;
inline constexpr std::uint32_t sparseSdfIndirectionTextureHeight = 32U;
inline constexpr std::uint32_t sparseSdfIndirectionZSliceStride = 64U;
inline constexpr std::uint32_t sparseSdfIndirectionTextureDepth = sparseSdfRingCount * sparseSdfIndirectionZSliceStride;

struct SparseSdfRingConfiguration {
    std::uint32_t gridDimensionHorizontal = 32U;
    std::uint32_t gridDimensionVertical = 24U;
    std::uint32_t wrapDimensionHorizontal = 32U;
    std::uint32_t wrapDimensionVertical = 32U;
    float brickEdgeMeters = 1.0f;
};

// Ring 0..3 cover Band A (0..150 m) at 0.125 m / 0.25 m / 0.50 m / 1.00 m voxel resolution.
inline constexpr std::array<SparseSdfRingConfiguration, sparseSdfRingCount> sparseSdfRingConfigurations{{
    {.gridDimensionHorizontal = 32U,
     .gridDimensionVertical = 24U,
     .wrapDimensionHorizontal = 32U,
     .wrapDimensionVertical = 32U,
     .brickEdgeMeters = 1.0f},
    {.gridDimensionHorizontal = 32U,
     .gridDimensionVertical = 24U,
     .wrapDimensionHorizontal = 32U,
     .wrapDimensionVertical = 32U,
     .brickEdgeMeters = 2.0f},
    {.gridDimensionHorizontal = 32U,
     .gridDimensionVertical = 24U,
     .wrapDimensionHorizontal = 32U,
     .wrapDimensionVertical = 32U,
     .brickEdgeMeters = 4.0f},
    {.gridDimensionHorizontal = 40U,
     .gridDimensionVertical = 32U,
     .wrapDimensionHorizontal = 64U,
     .wrapDimensionVertical = 32U,
     .brickEdgeMeters = 8.0f},
}};

inline constexpr std::uint32_t sparseSdfBrickEmptyAirSentinel = 0xFFFFFFFFU;
inline constexpr std::uint32_t sparseSdfBrickSolidInteriorSentinel = 0xFFFFFFFEU;
inline constexpr std::uint32_t sparseSdfBrickFallbackCoarserSentinel = 0xFFFFFFFDU;
inline constexpr std::uint32_t sparseSdfBrickUnbakedHeightfieldSentinel = 0xFFFFFFFCU;

// Unified 9-ring toroidal 2D ColumnContextClipmap (power-of-two 128x128 rings for single-cycle bitmask wrap;
// covers 0.5 m .. 1,048 km radius with dense mid-range coverage so pillars/ridges retain full elevation out to ~900 m
// without 500 m Nyquist pop-in; shared across Band A SDF, Band B/C Meshlets, Fluid, and LightingClipmap; 24.75 MiB).
inline constexpr std::uint32_t sparseSdfClipmapRingCount = 9U;
inline constexpr std::uint32_t sparseSdfClipmapRingSide = 128U;
inline constexpr std::uint32_t sparseSdfClipmapCellsPerRing = sparseSdfClipmapRingSide * sparseSdfClipmapRingSide;
inline constexpr std::uint32_t sparseSdfClipmapTotalCellCount =
    sparseSdfClipmapRingCount * sparseSdfClipmapCellsPerRing;
inline constexpr std::uint32_t sparseSdfClipmapEnvelopeTileDimension = 8U;
inline constexpr std::uint32_t sparseSdfClipmapEnvelopeTilesPerSide =
    sparseSdfClipmapRingSide / sparseSdfClipmapEnvelopeTileDimension;
inline constexpr std::uint32_t sparseSdfClipmapEnvelopeTilesPerRing =
    sparseSdfClipmapEnvelopeTilesPerSide * sparseSdfClipmapEnvelopeTilesPerSide;
inline constexpr std::uint32_t sparseSdfClipmapTotalEnvelopeTileCount =
    sparseSdfClipmapRingCount * sparseSdfClipmapEnvelopeTilesPerRing;
// Bounded 3.0 MiB chunked staging buffer for ColumnContextClipmap uploads (saves 21.75 MiB UMA vs 24.75 MiB full-size
// transfer buffer and eliminates 60-frame Metal staging-pool stall during continuous scrolling).
inline constexpr std::uint32_t sparseSdfClipmapTransferBufferBytes = 3U * 1024U * 1024U;
inline constexpr std::uint32_t sparseSdfGridUniformTransferBufferBytes = 512U;
inline constexpr std::array<float, sparseSdfClipmapRingCount> sparseSdfClipmapRingCellSpacingsMeters{
    0.5f, 2.0f, 5.0f, 10.0f, 20.0f, 96.0f, 384.0f, 2048.0f, 16384.0f,
};

// Mid-range Rings 3..4 (10 m -> 5 m effective, 20 m -> 10 m effective; 0..1,280 m) pack 2x2 sub-cell elevation
// midpoint residuals into the trailing 8 bytes of each 192-byte GpuColumnContextCell (0 B extra VRAM), making Ring 2
// (5 m) <-> Ring 3 (5 m effective) a 0.000 m exact lattice handoff and eliminating mid-range steep-cliff pulsing.
inline constexpr std::uint32_t sparseSdfSubcellElevationFirstRingIndex = 3U;
inline constexpr std::uint32_t sparseSdfSubcellElevationRingCount = 2U;
inline constexpr std::uint32_t sparseSdfSubcellElevationCellCount =
    sparseSdfSubcellElevationRingCount * sparseSdfClipmapCellsPerRing;

[[nodiscard]] constexpr bool clipmapRingUsesSubcellElevation(std::uint32_t ringIndex) noexcept {
    return ringIndex >= sparseSdfSubcellElevationFirstRingIndex &&
           ringIndex < sparseSdfSubcellElevationFirstRingIndex + sparseSdfSubcellElevationRingCount;
}

[[nodiscard]] constexpr float clipmapRingEffectiveElevationSpacingMeters(std::uint32_t ringIndex) noexcept {
    const float cellSpacingMeters =
        ringIndex < sparseSdfClipmapRingCount ? sparseSdfClipmapRingCellSpacingsMeters[ringIndex] : 16384.0f;
    return clipmapRingUsesSubcellElevation(ringIndex) ? (0.5f * cellSpacingMeters) : cellSpacingMeters;
}

// Dual 512-slot ping-pong epochs fit within the 10-bit (0..1023) packedMetadata indices so preserved outer clipmap
// rings keep valid table indices across same-planet chart re-anchors while newly rebuilt rings get 512 fresh slots.
inline constexpr std::uint32_t sparseSdfStackRecipesPerEpoch = 512U;
inline constexpr std::uint32_t sparseSdfMaximumStackRecipes = sparseSdfStackRecipesPerEpoch * 2U;
inline constexpr std::uint32_t sparseSdfStratigraphyRecordsPerEpoch = 512U;
inline constexpr std::uint32_t sparseSdfMaximumStratigraphyRecords = sparseSdfStratigraphyRecordsPerEpoch * 2U;
inline constexpr std::uint32_t sparseSdfMaximumHorizons = 16U;
inline constexpr std::uint32_t sparseSdfInternHashTableCapacity = 2048U;
inline constexpr std::uint32_t sparseSdfInternHashTableMask = sparseSdfInternHashTableCapacity - 1U;
inline constexpr std::uint32_t sparseSdfInternInvalidSlotIndex = 0xFFFFFFFFU;
inline constexpr std::uint32_t sparseSdfLocalFlowBaselineRingCount = 3U;
inline constexpr std::uint32_t sparseSdfLocalFlowBaselineCellCount =
    sparseSdfLocalFlowBaselineRingCount * sparseSdfClipmapCellsPerRing;

// Band A raymarching outer sphere and Band A<->B GPU meshlet inner cutout handoff (100..130 m -> 135 m -> 142 m).
inline constexpr float sparseSdfBandACutoutRadiusMeters = 135.0f;
inline constexpr float sparseSdfBandAOuterRadiusMeters = 142.0f;

// 3-frame CPU free-list quarantine prevents overwriting atlas bricks still referenced by in-flight GPU frames.
inline constexpr std::uint32_t sparseSdfSlotEvictionQuarantineFrames = 3U;

// Deterministic brick baking budgets (steady progressive streaming vs. cold Ring 3 warmup before Band A activates).
inline constexpr std::uint32_t sparseSdfProgressiveBrickBakeBudgetPerFrame = 768U;
inline constexpr std::uint32_t sparseSdfInitialWarmupBrickBakeBudgetPerFrame = 2048U;
inline constexpr std::uint32_t sparseSdfMaximumBakeJobsPerDispatch = 8192U;
inline constexpr std::uint32_t sparseSdfMaximumIndirectionUpdatesPerDispatch = 65536U;

// Lightweight Jolt collision bubble async prefetch trigger distances (288 KiB = 48 x 64 x 48 @ 0.5 m binary16)
// and near-terrain flight warm-up altitude so toggling FLY -> WALK starts with a valid 3D SDF field on Frame 0.
inline constexpr float sparseSdfCollisionBubbleHorizontalPrefetchMeters = 4.5f;
inline constexpr float sparseSdfCollisionBubbleVerticalPrefetchMeters = 2.5f;
inline constexpr double sparseSdfCollisionBubbleFlightWarmupAltitudeMeters = 120.0;

inline constexpr std::uint32_t sparseSdfColumnFlagHasWater = 1U;
inline constexpr std::uint32_t sparseSdfColumnFlagMoltenPlate = 2U;
inline constexpr std::uint32_t sparseSdfColumnFlagConsolidatedSeaIce = 4U;
inline constexpr std::uint32_t sparseSdfColumnFlagLiveDepositedOverride = 8U;
inline constexpr std::uint32_t sparseSdfColumnFlagHasActiveFluidSurface = 16U;
inline constexpr std::uint32_t sparseSdfColumnFlagIsOpaqueFluid = 32U;
inline constexpr std::uint32_t sparseSdfColumnFlagIsTerrestrialFluid = 64U;
inline constexpr std::uint32_t sparseSdfColumnFlagsBitMask = 0x7FU;
inline constexpr std::uint32_t sparseSdfColumnMetadataPreservedLowMask = 0x80FFFFFFU;

// Packs a 5-bit fallback matter class (0..31) into packedMetadata bits [20..23] (low 4 bits) and bit 31 (high bit).
[[nodiscard]] constexpr std::uint32_t packColumnFallbackMatterClassBits(std::uint32_t matterClass) noexcept {
    return ((matterClass & 0x0FU) << 20U) | (((matterClass >> 4U) & 1U) << 31U);
}

[[nodiscard]] constexpr std::uint32_t unpackColumnFallbackMatterClass(std::uint32_t packedMetadata) noexcept {
    return ((packedMetadata >> 20U) & 0x0FU) | ((packedMetadata >> 27U) & 0x10U);
}

inline constexpr float sparseSdfGridFlagBandAActiveBit = 1.0f;
inline constexpr std::uint32_t sparseSdfGridFlagBandAActive = 1U;
inline constexpr std::uint32_t sparseSdfGridFlagClipmapValid = 2U;

inline constexpr std::size_t sparseSdfMaximumAllowedGpuBytes = 250ULL * 1024ULL * 1024ULL;

static_assert(sparseSdfAtlasWidthTexels == 360U);
static_assert(sparseSdfAtlasHeightTexels == 360U);
static_assert(sparseSdfAtlasDepthTexels == 288U);
static_assert(sparseSdfTotalBrickSlotCapacity == 51200U);
static_assert(sparseSdfClipmapTotalCellCount == 147456U);
static_assert(sparseSdfMaximumStackRecipes <= 1024U && sparseSdfMaximumStratigraphyRecords <= 1024U);

} // namespace derivean::terrain::sparseSdf
