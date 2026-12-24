#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Linear HDR offscreen scene format and subtle physical optical veiling glare settings
// (Jimenez 2014, SIGGRAPH Advances in Real-Time Rendering, see docs/credits.md).
inline constexpr SDL_GPUTextureFormat hdrSceneTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t hdrBloomMipCount = 5U;
inline constexpr std::uint32_t hdrBloomComputeThreadGroupSize = 8U;

// Soft-knee threshold in exposed linear radiance units:
// Hard zero floor = threshold - softKnee = 0.95 -> strictly 0.0 glare on all sunlit/moonlit matte rock
// (albedo 0.08..0.35, exposed radiance <= 0.55; even bright regolith/rock <= 0.85), while incandescent
// magma/lava (> ~1,600 K), solar photosphere/corona, and bolide flashes bloom naturally before AgX.
inline constexpr float hdrBloomThresholdRadiance = 1.20f;
inline constexpr float hdrBloomSoftKneeRadiance = 0.25f;
inline constexpr float hdrBloomIntensity = 0.040f;
inline constexpr float hdrBloomUpsampleScatterWeight = 0.65f;
inline constexpr float hdrBloomFilterRadiusTexels = 1.0f;
inline constexpr float hdrSceneMaximumHalfFloatRadiance = 65000.0f;

static_assert(hdrBloomMipCount == 5U);
static_assert(hdrBloomThresholdRadiance > hdrBloomSoftKneeRadiance);
static_assert(hdrBloomSoftKneeRadiance > 0.0f);
static_assert(hdrBloomIntensity >= 0.035f && hdrBloomIntensity <= 0.045f);
static_assert(hdrBloomFilterRadiusTexels == 1.0f);

} // namespace derivean::render::world
