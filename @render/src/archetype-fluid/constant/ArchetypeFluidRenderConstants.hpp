#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::archetypeFluid {

inline constexpr std::uint32_t archetypeFluidGridPointsPerSide = 17U;
inline constexpr std::uint32_t archetypeFluidCellsPerSide = archetypeFluidGridPointsPerSide - 1U;
inline constexpr std::uint32_t archetypeFluidMacroCellsPerSide = archetypeFluidCellsPerSide / 2U;
inline constexpr std::uint32_t archetypeFluidVertexCountPerTile =
    archetypeFluidGridPointsPerSide * archetypeFluidGridPointsPerSide;
inline constexpr std::uint32_t archetypeFluidMaximumTrianglesPerTile =
    archetypeFluidMacroCellsPerSide * archetypeFluidMacroCellsPerSide * 8U;
inline constexpr std::uint32_t archetypeFluidMaximumIndexCountPerTile = archetypeFluidMaximumTrianglesPerTile * 3U;

inline constexpr SDL_GPUTextureFormat archetypeFluidHdrColorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat archetypeFluidDepthCopyFormat = SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;

inline constexpr std::size_t archetypeFluidMaximumCachedTiles = 2048U;
inline constexpr std::size_t archetypeFluidMaximumResidentGpuSlots = 1536U;
inline constexpr std::uint32_t archetypeFluidInitialVertexArenaCount = 32'768U;
inline constexpr std::uint32_t archetypeFluidMaximumVertexArenaCount = 1'048'576U;
inline constexpr std::uint32_t archetypeFluidInitialIndexArenaCount = 131'072U;
inline constexpr std::uint32_t archetypeFluidMaximumIndexArenaCount = 4'194'304U;

inline constexpr std::size_t archetypeFluidWarmupBuildBudgetPerFrame = 64U;
inline constexpr std::size_t archetypeFluidSteadyBuildBudgetPerFrame = 16U;
inline constexpr std::size_t archetypeFluidMaximumProgressiveUploadBytesPerFrame = 512U * 1024U;

// Data-driven continuous pass classification thresholds matching the FluidChannel contract.
inline constexpr float archetypeFluidOpaqueMeltThreshold = 0.01f;
inline constexpr float archetypeFluidOpaqueConsolidatedIceThreshold = 0.55f;
inline constexpr float archetypeFluidMinimumPresenceThreshold = 0.01f;

static_assert(archetypeFluidGridPointsPerSide == 17U);
static_assert(archetypeFluidCellsPerSide == 16U);
static_assert(archetypeFluidVertexCountPerTile == 289U);
static_assert(archetypeFluidMaximumIndexCountPerTile == 1536U);

} // namespace derivean::render::archetypeFluid
