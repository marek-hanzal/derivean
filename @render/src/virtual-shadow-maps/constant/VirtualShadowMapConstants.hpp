#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::virtualShadowMaps {

// Clipmap Virtual Shadow Maps (VSM) with Persistent Physical Page Cache constants matching
// VirtualShadowMapShared.slang. Reference: Epic Games / Wright, Karis & Wihlidal (2021-2022) Virtual Shadow Maps
// (docs/credits.md).
inline constexpr std::uint32_t virtualShadowClipmapLevelCount = 10U;
inline constexpr std::uint32_t virtualShadowPagesPerClipmapSide = 16U;
inline constexpr std::uint32_t virtualShadowPagesPerClipmapLevel =
    virtualShadowPagesPerClipmapSide * virtualShadowPagesPerClipmapSide;
inline constexpr std::uint32_t virtualShadowTotalVirtualPageCount =
    virtualShadowClipmapLevelCount * virtualShadowPagesPerClipmapLevel;

inline constexpr std::uint32_t virtualShadowPageResolutionTexels = 128U;
inline constexpr std::uint32_t virtualShadowPhysicalAtlasSidePages = 32U;
inline constexpr std::uint32_t virtualShadowPhysicalPoolPageCount =
    virtualShadowPhysicalAtlasSidePages * virtualShadowPhysicalAtlasSidePages;
inline constexpr std::uint32_t virtualShadowPhysicalAtlasResolutionTexels =
    virtualShadowPhysicalAtlasSidePages * virtualShadowPageResolutionTexels;

// Level 0 texel = 0.125 m (16 m page, +-128 m half-extent) scaling 2x per level to Level 9 = 64 m (+-65.5 km).
inline constexpr float virtualShadowLevelZeroTexelSizeMeters = 0.125f;
inline constexpr float virtualShadowLevelZeroPageSizeMeters =
    virtualShadowLevelZeroTexelSizeMeters * static_cast<float>(virtualShadowPageResolutionTexels);

inline constexpr std::uint32_t virtualShadowMaximumDirtyPagesPerFrame = 256U;
inline constexpr std::uint32_t virtualShadowProgressiveDirtyPageBudget = 32U;
inline constexpr std::uint32_t virtualShadowMaximumPatchPageDrawPairs = 65536U;
inline constexpr std::uint32_t virtualShadowMaximumInvalidationRegions = 8U;

// Angular threshold (~0.143 deg) before rotating solar/lunar direction invalidates cached shadow pages.
inline constexpr float virtualShadowLightAngularInvalidationRadians = 0.0025f;
// Observer displacement along the light ray before re-centering cache-epoch depth origin.
inline constexpr float virtualShadowEpochDepthDriftInvalidationMeters = 4000.0f;

inline constexpr float virtualShadowFarHorizonFadeStartMeters = 48000.0f;
inline constexpr float virtualShadowFarHorizonFadeEndMeters = 60000.0f;

inline constexpr std::uint32_t virtualShadowCounterWordCount = 24U;
inline constexpr std::uint32_t virtualShadowClearIndirectDrawByteOffset = 8U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualShadowCullIndirectDispatchByteOffset = 12U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualShadowTerrainIndirectDrawByteOffset = 16U * sizeof(std::uint32_t);
inline constexpr std::uint32_t virtualShadowTelemetryRingSlotCount = 3U;

inline constexpr std::uint32_t virtualShadowLightSelectorNone = 0U;
inline constexpr std::uint32_t virtualShadowLightSelectorSun = 1U;
inline constexpr std::uint32_t virtualShadowLightSelectorMoon = 2U;

inline constexpr std::uint32_t virtualShadowPrepareThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualShadowMarkThreadGroupSize = 8U;
inline constexpr std::uint32_t virtualShadowAllocateThreadGroupSize = 256U;
inline constexpr std::uint32_t virtualShadowCullThreadGroupSize = 256U;

} // namespace derivean::render::virtualShadowMaps
