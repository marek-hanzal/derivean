#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::contactShadows {

// Screen-Space Contact Shadows (10-step Reverse-Z raymarch) and 4-slice analytical solid-angle Bent Normals
// packed into a single 4 B/px R8G8B8A8_UNORM texture (.rg = octahedral bent normal, .b = sky visibility, .a = contact
// shadow).
inline constexpr SDL_GPUTextureFormat contactShadowTextureFormat = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
inline constexpr std::size_t contactShadowTextureBytesPerTexel = 4ULL;
inline constexpr std::uint32_t contactShadowComputeThreadGroupSize = 8U;

inline constexpr float defaultContactShadowFadeEndMeters = 64.0f;
inline constexpr float defaultContactShadowRayLengthScale = 0.12f;
inline constexpr float defaultContactShadowThicknessScale = 0.18f;
inline constexpr float defaultBentNormalWorldRadiusMeters = 1.50f;

static_assert(contactShadowComputeThreadGroupSize == 8U);
static_assert(defaultContactShadowFadeEndMeters > 4.0f);
static_assert(defaultContactShadowRayLengthScale > 0.0f);
static_assert(defaultContactShadowThicknessScale > 0.0f);
static_assert(defaultBentNormalWorldRadiusMeters > 0.25f);

} // namespace derivean::render::contactShadows
