#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Linear HDR offscreen scene format and physical optical veiling glare settings
// (Jimenez 2014, SIGGRAPH Advances in Real-Time Rendering, see docs/credits.md).
inline constexpr SDL_GPUTextureFormat hdrSceneTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t hdrBloomMipCount = 6U;
inline constexpr std::uint32_t hdrBloomComputeThreadGroupSize = 8U;

// Soft-knee threshold in exposed linear radiance units:
// Hard zero floor = threshold - softKnee = 0.88 -> strictly 0.0 glare on sunlit/moonlit matte rock (<= 0.55) and
// sunlit alpine snowpack (<= 0.85), while incandescent molten rifts and upwelling pools (> ~1,600 K, exposed
// linear radiance 2.0..25.0+), solar photosphere/corona, and bolide flashes radiate wide fiery halos before AgX.
inline constexpr float hdrBloomThresholdRadiance = 1.15f;
inline constexpr float hdrBloomSoftKneeRadiance = 0.25f;
inline constexpr float hdrBloomIntensity = 0.24f;
inline constexpr float hdrBloomUpsampleScatterWeight = 0.80f;
inline constexpr float hdrBloomFilterRadiusTexels = 1.0f;
inline constexpr float hdrSceneMaximumHalfFloatRadiance = 65000.0f;

static_assert(hdrBloomMipCount == 6U);
static_assert(hdrBloomThresholdRadiance > hdrBloomSoftKneeRadiance);
static_assert(hdrBloomSoftKneeRadiance > 0.0f);
static_assert(hdrBloomIntensity >= 0.035f && hdrBloomIntensity <= 0.45f);
static_assert(hdrBloomFilterRadiusTexels == 1.0f);

} // namespace derivean::render::world
