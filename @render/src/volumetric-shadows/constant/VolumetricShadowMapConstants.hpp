#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::volumetricShadows {

inline constexpr std::uint32_t volumetricBeerShadowResolutionTexels = 256U;
inline constexpr std::uint32_t volumetricBeerShadowCascadeCount = 2U;
inline constexpr std::uint32_t volumetricBeerShadowThreadGroupSize = 8U;

// Cascade 0: +/-4,096 m local (32 m/texel) for crisp cumulus, orographic clouds, and smoke/pyroclastic/avalanche
// plumes. Cascade 1: +/-48,000 m regional (375 m/texel) for storm fronts, mid-layer altostratus, and cloud-to-cloud
// shadows.
inline constexpr float volumetricBeerShadowCascadeZeroHalfExtentMeters = 4096.0f;
inline constexpr float volumetricBeerShadowCascadeOneHalfExtentMeters = 48000.0f;

// Storage buffer layout: 64 uint32 header words (256 bytes) + 2 x 256 x 256 packed half2 uint32 texels (512 KiB).
inline constexpr std::uint32_t volumetricBeerShadowHeaderWordCount = 64U;
inline constexpr std::uint32_t volumetricBeerShadowTexelsPerCascade =
    volumetricBeerShadowResolutionTexels * volumetricBeerShadowResolutionTexels;
inline constexpr std::uint32_t volumetricBeerShadowTotalWordCount =
    volumetricBeerShadowHeaderWordCount + volumetricBeerShadowCascadeCount * volumetricBeerShadowTexelsPerCascade;
inline constexpr std::uint32_t volumetricBeerShadowBufferByteSize =
    volumetricBeerShadowTotalWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
inline constexpr std::uint32_t volumetricBeerShadowFallbackBufferByteSize =
    volumetricBeerShadowHeaderWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));

inline constexpr std::uint32_t volumetricBeerShadowMaximumPlumes = 16U;
inline constexpr std::uint32_t volumetricBeerShadowWordsPerPlume = 7U;

inline constexpr terrain::EmbeddedComputePipelineSpecification bakeVolumetricBeerShadowMapPipelineSpecification{
    .resourcePath = "shader/volumetric-shadows/BakeVolumetricBeerShadowMap.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 1U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 0U,
    .uniformBufferCount = 1U,
    .threadCountX = volumetricBeerShadowThreadGroupSize,
    .threadCountY = volumetricBeerShadowThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 3U,
};

} // namespace derivean::render::volumetricShadows
