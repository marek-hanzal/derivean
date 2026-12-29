#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Compact 32-byte (2 x float4) GPU vertex safe-float material packing layout matching VolumetricTerrain.vert.slang.
inline constexpr std::uint32_t volumetricMaterialSafeFloatExponentTagBits = 0x20000000U;
inline constexpr std::uint32_t volumetricOcclusionBitMask = 0xFFU;
inline constexpr std::uint32_t volumetricPrimaryMatterBitShift = 8U;
inline constexpr std::uint32_t volumetricSecondaryMatterBitShift = 12U;
inline constexpr std::uint32_t volumetricSecondaryBlendBitShift = 16U;
inline constexpr std::uint32_t volumetricStratigraphicPhaseBitShift = 20U;
inline constexpr std::uint32_t volumetricWetnessBitShift = 24U;
inline constexpr std::uint32_t volumetricFourBitChannelMask = 0x0FU;

// Off-screen 360-degree shadow caster radius clamped to active cascade shadow coverage (480 m) plus a 32 m
// conservative grazing-sun margin (512 m total), eliminating wasted 512..1,024 m off-screen brick builds.
inline constexpr double volumetricOffScreenShadowCasterCutoffRadiusMeters =
    static_cast<double>(cascadeShadowSplitFarMeters.back()) + 32.0;

// Persistent GPU brick arena capacities and progressive streaming budgets for 16^3 volumetric bricks.
inline constexpr std::uint32_t volumetricInitialVertexArenaCount = 1'048'576U;
inline constexpr std::uint32_t volumetricMaximumVertexArenaCount = 4'194'304U;
inline constexpr std::uint32_t volumetricInitialIndexArenaCount = 4'194'304U;
inline constexpr std::uint32_t volumetricMaximumIndexArenaCount = 16'777'216U;
inline constexpr std::uint32_t volumetricMaximumVerticesPerBrick = 65'535U;
inline constexpr std::uint32_t volumetricWarmupBuildBudgetPerFrame = 192U;
inline constexpr std::uint32_t volumetricSteadyBuildBudgetPerFrame = 128U;
inline constexpr std::uint64_t volumetricGpuBrickStaleGraceFrames = 180U;
inline constexpr std::size_t volumetricCpuCacheMaximumResidentBricks = 10'240U;
inline constexpr std::size_t volumetricGpuBrickMaximumResidentCount = 8'192U;

} // namespace derivean::render::world
