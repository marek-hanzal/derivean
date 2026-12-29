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
inline constexpr std::uint32_t archetypeFluidCoarseEdgeVariantCount = 16U;

inline constexpr SDL_GPUTextureFormat archetypeFluidHdrColorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat archetypeFluidDepthCopyFormat = SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;

inline constexpr std::size_t archetypeFluidMaximumCachedTiles = 4096U;
inline constexpr std::size_t archetypeFluidMaximumResidentGpuSlots = 3072U;
inline constexpr std::uint32_t archetypeFluidInitialVertexArenaCount = 65'536U;
inline constexpr std::uint32_t archetypeFluidMaximumVertexArenaCount = 1'048'576U;

inline constexpr std::size_t archetypeFluidWarmupBuildBudgetPerFrame = 96U;
inline constexpr std::size_t archetypeFluidSteadyBuildBudgetPerFrame = 48U;
inline constexpr std::size_t archetypeFluidMaximumProgressiveUploadBytesPerFrame = 1024U * 1024U;

// Canonical LOD-independent elevation filter width matching CompositeWaterFlowSeaIceOverlay.hpp so every shared
// border vertex between adjacent fine and coarse fluid tiles samples bitwise-identical elevation and wave state.
inline constexpr double archetypeFluidCanonicalFilterWidthMeters = 0.25;

// Data-driven continuous pass classification thresholds matching the FluidChannel contract.
inline constexpr float archetypeFluidOpaqueMeltThreshold = 0.01f;
inline constexpr float archetypeFluidOpaqueConsolidatedIceThreshold = 0.55f;
inline constexpr float archetypeFluidMinimumPresenceThreshold = 0.01f;

static_assert(archetypeFluidGridPointsPerSide == 17U);
static_assert(archetypeFluidCellsPerSide == 16U);
static_assert(archetypeFluidVertexCountPerTile == 289U);
static_assert(archetypeFluidMaximumIndexCountPerTile == 1536U);
static_assert(archetypeFluidCoarseEdgeVariantCount == 16U);

} // namespace derivean::render::archetypeFluid
