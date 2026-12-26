#pragma once

#include <cstdint>

namespace derivean::render::world {

// Deterministic zero-external-asset 512x512 mipmapped Geological Micro-Detail Texture2DArray contract.
// Array 0 (normalHeightCavity): R = nx*0.5+0.5, G = ny*0.5+0.5, B = height [0..1], A = cavity AO [0.15..1.0].
// Array 1 (materialDetail): R = albedo modulation (0.5 neutral), G = micro-roughness offset (0.5 neutral),
// B = Toksvig unresolved micro-normal slope variance (0 at mip 0), A = convex fracture edge wear [0..1].
inline constexpr std::uint32_t surfaceDetailTextureWidthTexels = 512U;
inline constexpr std::uint32_t surfaceDetailTextureHeightTexels = 512U;
inline constexpr std::uint32_t surfaceDetailTextureTexelCount =
    surfaceDetailTextureWidthTexels * surfaceDetailTextureHeightTexels;
inline constexpr std::uint32_t surfaceDetailTextureMipLevelCount = 10U;
inline constexpr std::uint32_t surfaceDetailTextureLayerCount = 7U;
inline constexpr std::uint32_t surfaceDetailTextureSliceCount =
    surfaceDetailTextureLayerCount * surfaceDetailTextureMipLevelCount;
inline constexpr std::uint32_t surfaceDetailTextureChannelsPerTexel = 4U;

inline constexpr std::uint32_t graniteGneissDetailLayerIndex = 0U;
inline constexpr std::uint32_t stratifiedSandstoneDetailLayerIndex = 1U;
inline constexpr std::uint32_t columnarBasaltDetailLayerIndex = 2U;
inline constexpr std::uint32_t karstLimestoneDetailLayerIndex = 3U;
inline constexpr std::uint32_t talusScreeClastsDetailLayerIndex = 4U;
inline constexpr std::uint32_t soilLoamTurfDetailLayerIndex = 5U;
inline constexpr std::uint32_t snowSastrugiSandRipplesDetailLayerIndex = 6U;

inline constexpr float surfaceDetailCavityOcclusionMinimum = 0.15f;
inline constexpr float surfaceDetailCavityOcclusionMaximum = 1.0f;
inline constexpr float surfaceDetailNeutralModulation = 0.5f;
inline constexpr float surfaceDetailSamplerMaximumAnisotropy = 4.0f;
inline constexpr std::uint32_t surfaceDetailDefaultFirstFragmentSlot = 10U;

} // namespace derivean::render::world
