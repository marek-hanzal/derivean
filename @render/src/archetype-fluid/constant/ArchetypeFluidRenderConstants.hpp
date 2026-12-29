#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::archetypeFluid {

inline constexpr std::uint32_t archetypeFluidGridPointsPerSide = 33U;
inline constexpr std::uint32_t archetypeFluidCellsPerSide = archetypeFluidGridPointsPerSide - 1U;
inline constexpr std::uint32_t archetypeFluidMacroCellsPerSide = archetypeFluidCellsPerSide / 2U;
inline constexpr std::uint32_t archetypeFluidSurfaceVertexCountPerTile =
    archetypeFluidGridPointsPerSide * archetypeFluidGridPointsPerSide;
inline constexpr std::uint32_t archetypeFluidPerimeterSkirtVertexCountPerTile = 4U * archetypeFluidCellsPerSide;
inline constexpr std::uint32_t archetypeFluidVertexCountPerTile =
    archetypeFluidSurfaceVertexCountPerTile + archetypeFluidPerimeterSkirtVertexCountPerTile;
inline constexpr std::uint32_t archetypeFluidMaximumSurfaceTrianglesPerTile =
    archetypeFluidMacroCellsPerSide * archetypeFluidMacroCellsPerSide * 8U;
inline constexpr std::uint32_t archetypeFluidMaximumSkirtTrianglesPerTile = 4U * archetypeFluidCellsPerSide * 2U;
inline constexpr std::uint32_t archetypeFluidMaximumTrianglesPerTile =
    archetypeFluidMaximumSurfaceTrianglesPerTile + archetypeFluidMaximumSkirtTrianglesPerTile;
inline constexpr std::uint32_t archetypeFluidMaximumIndexCountPerTile = archetypeFluidMaximumTrianglesPerTile * 3U;
inline constexpr std::uint32_t archetypeFluidCoarseEdgeVariantCount = 16U;

inline constexpr double archetypeFluidSkirtDropEdgeFraction = 0.12;
inline constexpr double archetypeFluidMinimumSkirtDropMeters = 1.5;
inline constexpr double archetypeFluidMaximumSkirtDropMeters = 16.0;

inline constexpr SDL_GPUTextureFormat archetypeFluidHdrColorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat archetypeFluidDepthCopyFormat = SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;

inline constexpr std::size_t archetypeFluidMaximumCachedTiles = 6144U;
inline constexpr std::size_t archetypeFluidMaximumResidentGpuSlots = 2048U;
inline constexpr std::uint32_t archetypeFluidInitialVertexArenaCount = 524'288U;
inline constexpr std::uint32_t archetypeFluidMaximumVertexArenaCount = 4'194'304U;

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

static_assert(archetypeFluidGridPointsPerSide == 33U);
static_assert(archetypeFluidCellsPerSide == 32U);
static_assert(archetypeFluidSurfaceVertexCountPerTile == 1089U);
static_assert(archetypeFluidPerimeterSkirtVertexCountPerTile == 128U);
static_assert(archetypeFluidVertexCountPerTile == 1217U);
static_assert(archetypeFluidVertexCountPerTile < 65535U);
static_assert(archetypeFluidMaximumIndexCountPerTile == 6912U);
static_assert(archetypeFluidCoarseEdgeVariantCount == 16U);
static_assert(archetypeFluidMaximumResidentGpuSlots * archetypeFluidVertexCountPerTile <=
              archetypeFluidMaximumVertexArenaCount);

} // namespace derivean::render::archetypeFluid
