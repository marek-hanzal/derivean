#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::visibilityBitmaskOcclusion {

// Compute workgroup tile dimension shared across raw bitmask evaluation and bilateral spatial denoise.
inline constexpr std::uint32_t visibilityBitmaskComputeThreadGroupSize = 8U;

// Compact RGBA16F output packing RGB 1-bounce linear HDR micro-bounce irradiance and A visibility bitmask occlusion.
inline constexpr SDL_GPUTextureFormat visibilityBitmaskTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t visibilityBitmaskTextureBytesPerTexel = 8U;

// Feature flag bits matching VisibilityBitmaskOcclusionCommon.slang.
inline constexpr std::uint32_t visibilityBitmaskFlagHierarchicalDepthActive = 1U;
inline constexpr std::uint32_t visibilityBitmaskFlagPreviousColorValid = 2U;
inline constexpr std::uint32_t visibilityBitmaskFlagMicroBounceEnabled = 4U;

// Physically calibrated default world-space search, thin-occluder thickness, micro-bounce, and distance fade bounds.
inline constexpr float defaultVisibilityBitmaskWorldRadiusMeters = 2.6f;
inline constexpr float defaultVisibilityBitmaskBaseThicknessMeters = 0.82f;
inline constexpr float defaultVisibilityBitmaskThicknessDepthScale = 0.055f;
inline constexpr float defaultVisibilityBitmaskMicroBounceIntensity = 0.65f;
inline constexpr float defaultVisibilityBitmaskMaximumBounceLuminance = 6.0f;
inline constexpr float defaultVisibilityBitmaskFadeStartMeters = 68.0f;
inline constexpr float defaultVisibilityBitmaskFadeEndMeters = 108.0f;
inline constexpr float defaultVisibilityBitmaskMinimumScreenRadiusPixels = 4.0f;
inline constexpr float defaultVisibilityBitmaskMaximumScreenRadiusHeightFraction = 0.18f;

// Bilateral spatial denoise edge-stopping defaults.
inline constexpr float defaultVisibilityBitmaskFilterRelativeDepthThreshold = 0.025f;
inline constexpr float defaultVisibilityBitmaskFilterMinimumDepthThresholdMeters = 0.04f;
inline constexpr float defaultVisibilityBitmaskFilterStrength = 1.0f;

// Temporal reprojection validity gates preventing stale micro-bounce bleeding across camera cuts or teleports.
inline constexpr float maximumPreviousColorReprojectionEyeJumpMeters = 8.0f;
inline constexpr float minimumPreviousColorReprojectionOrientationCosine = 0.90f;

} // namespace derivean::render::visibilityBitmaskOcclusion
