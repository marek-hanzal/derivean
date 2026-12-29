#pragma once

#include <array>
#include <cstdint>

namespace derivean::render::world {

// Parallel-split 4-cascade shadow configuration reaching 4,800 m (Zhang, Sun, Xu & Lun 2006; see docs/credits.md).
inline constexpr std::uint32_t cascadeShadowLayerCount = 4U;
inline constexpr std::uint32_t cascadeShadowMapResolution = 2048U;
inline constexpr float cascadeShadowNearPlaneMeters = 0.06f;
inline constexpr std::array<float, cascadeShadowLayerCount> cascadeShadowSplitFarMeters{36.0f, 180.0f, 960.0f, 4800.0f};
inline constexpr std::array<float, cascadeShadowLayerCount> cascadeShadowNormalOffsetScales{1.0f, 1.0f, 0.90f, 0.80f};
inline constexpr float cascadeShadowHorizonBlendStartMeters = 3800.0f;
inline constexpr float cascadeShadowHorizonBlendEndMeters = 4800.0f;
inline constexpr double cascadeShadowCasterPullbackMeters = 10000.0;
inline constexpr double cascadeShadowReceiverDepthMarginMeters = 2000.0;
inline constexpr double cascadeShadowSunHorizonDotThreshold = -0.04;
inline constexpr double cascadeShadowMoonHorizonDotThreshold = -0.02;
inline constexpr float cascadeShadowMinimumLightIrradianceScale = 1.0e-5f;

} // namespace derivean::render::world
