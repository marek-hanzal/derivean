#pragma once

#include <array>
#include <cstdint>

namespace derivean::render::world {

// Parallel-split cascade shadow configuration (Zhang, Sun, Xu & Lun 2006; see docs/credits.md).
inline constexpr std::uint32_t cascadeShadowLayerCount = 3U;
inline constexpr std::uint32_t cascadeShadowMapResolution = 2048U;
inline constexpr float cascadeShadowNearPlaneMeters = 0.06f;
inline constexpr std::array<float, cascadeShadowLayerCount> cascadeShadowSplitFarMeters{24.0f, 110.0f, 480.0f};
inline constexpr float cascadeShadowHorizonBlendStartMeters = 380.0f;
inline constexpr float cascadeShadowHorizonBlendEndMeters = 480.0f;
inline constexpr double cascadeShadowCasterPullbackMeters = 2500.0;
inline constexpr double cascadeShadowReceiverDepthMarginMeters = 500.0;
inline constexpr double cascadeShadowSunHorizonDotThreshold = -0.04;
inline constexpr double cascadeShadowMoonHorizonDotThreshold = -0.02;
inline constexpr float cascadeShadowMinimumLightIrradianceScale = 1.0e-5f;

} // namespace derivean::render::world
