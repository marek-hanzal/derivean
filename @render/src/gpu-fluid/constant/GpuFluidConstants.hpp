#pragma once

#include "hdr-bloom/constant/HdrBloomSettings.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::gpuFluid {

// 15 concentric GPU fluid meshlet rings (8x8 quads + 32 perimeter skirts = 113 vertices, 576 indices per meshlet):
// Ring 0 spans [-32..+32 m] at 0.5 m vertex spacing; Ring 14 reaches +-524 km planetary horizon.
inline constexpr std::uint32_t gpuFluidMeshletRingGridSide = 16U;
inline constexpr std::uint32_t gpuFluidMeshletInnerHoleSide = 8U;
inline constexpr std::uint32_t gpuFluidMeshletRingZeroCount = gpuFluidMeshletRingGridSide * gpuFluidMeshletRingGridSide;
inline constexpr std::uint32_t gpuFluidMeshletOuterRingCount =
    gpuFluidMeshletRingZeroCount - (gpuFluidMeshletInnerHoleSide * gpuFluidMeshletInnerHoleSide);
inline constexpr std::uint32_t gpuFluidMeshletRingCount = 15U;
inline constexpr std::uint32_t gpuFluidMeshletTotalCount =
    gpuFluidMeshletRingZeroCount + (gpuFluidMeshletRingCount - 1U) * gpuFluidMeshletOuterRingCount;
inline constexpr double gpuFluidRingZeroMeshletEdgeMeters = 4.0;

inline constexpr std::uint32_t gpuFluidKindEmpty = 0U;
inline constexpr std::uint32_t gpuFluidKindTranslucent = 1U;
inline constexpr std::uint32_t gpuFluidKindOpaque = 2U;

inline constexpr std::uint32_t gpuFluidShadowCascadeCount = 4U;
inline constexpr std::uint32_t gpuFluidIndirectSlotOpaqueCamera = 0U;
inline constexpr std::uint32_t gpuFluidIndirectSlotTranslucentCamera = 1U;
inline constexpr std::uint32_t gpuFluidIndirectSlotOpaqueShadowBase = 2U;
inline constexpr std::uint32_t gpuFluidIndirectSlotCount =
    gpuFluidIndirectSlotOpaqueShadowBase + gpuFluidShadowCascadeCount;

inline constexpr SDL_GPUTextureFormat gpuFluidHdrColorFormat = world::hdrSceneTextureFormat;
inline constexpr SDL_GPUTextureFormat gpuFluidDepthCopyFormat = SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;

static_assert(gpuFluidMeshletRingZeroCount == 256U);
static_assert(gpuFluidMeshletOuterRingCount == 192U);
static_assert(gpuFluidMeshletTotalCount == 2944U);
static_assert(gpuFluidIndirectSlotCount == 6U);

} // namespace derivean::render::gpuFluid
