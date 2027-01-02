#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Reserved 3-bit channel identifiers stored in the high bits of visibilityPayloadTexture.x (R32G32_UINT).
enum class VisibilityChannelIdentifier : std::uint32_t {
    EmptySky = 0U,
    GpuTerrainMeshlet = 1U,
    ProceduralArchetypeMeshlet = 2U,
    OpaqueFluid = 4U,
    DynamicSurfaceVoxel = 5U,
    SparseSignedDistanceField = 6U,
    ThreeDimensionalSurfel = 7U,
};

inline constexpr std::uint32_t visibilityChannelShiftBits = 29U;
inline constexpr std::uint32_t visibilityDrawIdentifierMask = 0x1FFFFFFFU;
inline constexpr std::uint32_t dynamicVoxelPrimitiveBitCount = 12U;

inline constexpr std::uint32_t visibilityComputeThreadGroupSize = 8U;
inline constexpr std::uint32_t deferredTileResetThreadGroupSize = 16U;
inline constexpr std::uint32_t deferredTileClassifyThreadGroupSize = 16U;
inline constexpr std::uint32_t deferredShadingTileSizePixels = 32U;
inline constexpr std::uint32_t deferredTileBinFastVirtualTerrain = 0U;
inline constexpr std::uint32_t deferredTileBinFastDrySingleHorizontal = 1U;
inline constexpr std::uint32_t deferredTileBinFastDryDualHorizontal = 2U;
inline constexpr std::uint32_t deferredTileBinFastWetSingleHorizontal = 3U;
inline constexpr std::uint32_t deferredTileBinFastDryTriplanar = 4U;
inline constexpr std::uint32_t deferredTileBinGeneral = 5U;
inline constexpr std::uint32_t deferredFullRateTileBinCount = 6U;
inline constexpr std::uint32_t deferredTileBinCoarseFastVirtualTerrain = 6U;
inline constexpr std::uint32_t deferredTileBinCoarseFastDrySingleHorizontal = 7U;
inline constexpr std::uint32_t deferredTileBinCoarseFastDryDualHorizontal = 8U;
inline constexpr std::uint32_t deferredTileBinCoarseFastWetSingleHorizontal = 9U;
inline constexpr std::uint32_t deferredTileBinCoarseFastDryTriplanar = 10U;
inline constexpr std::uint32_t deferredTileBinCoarseGeneral = 11U;
inline constexpr std::uint32_t deferredTileBinCoarseVrsComposite = 12U;
inline constexpr std::uint32_t deferredTileBinCount = 13U;
inline constexpr std::uint32_t deferredIndirectDrawCommandByteSize = 16U;
inline constexpr std::uint32_t variableRateShadingTelemetryRingSlotCount = 3U;
inline constexpr float variableRateShadingDefaultFoveaNormalizedRadius = 0.45f;
inline constexpr float variableRateShadingDefaultMotionThresholdPixels = 3.0f;
inline constexpr float variableRateShadingDefaultFogTransmittanceThreshold = 0.48f;
inline constexpr std::uint32_t resolvedSurfaceSampleByteSize = 32U;
inline constexpr std::uint32_t initialVisibilityDrawRecordCapacity = 4096U;
inline constexpr std::uint32_t maximumVisibilityDrawRecordCapacity = 65536U;

inline constexpr SDL_GPUTextureFormat visibilityPayloadTextureFormat = SDL_GPU_TEXTUREFORMAT_R32G32_UINT;
inline constexpr SDL_GPUTextureFormat visibilityHardwareDepthFormat = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;

[[nodiscard]] constexpr std::uint32_t packVisibilityChannelHeader(VisibilityChannelIdentifier channelIdentifier,
                                                                  std::uint32_t drawIdentifier) noexcept {
    return (static_cast<std::uint32_t>(channelIdentifier) << visibilityChannelShiftBits) |
           (drawIdentifier & visibilityDrawIdentifierMask);
}

[[nodiscard]] constexpr std::uint32_t visibilityChannelBitMask(VisibilityChannelIdentifier channelIdentifier) noexcept {
    return 1U << static_cast<std::uint32_t>(channelIdentifier);
}

} // namespace derivean::render::visibilityBuffer
