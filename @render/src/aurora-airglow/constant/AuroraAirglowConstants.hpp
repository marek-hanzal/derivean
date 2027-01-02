#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::render::auroraAirglow {

inline constexpr std::uint32_t auroraLayerMaximumWidthPixels = 640U;
inline constexpr std::uint32_t auroraLayerMaximumHeightPixels = 360U;
inline constexpr std::uint32_t auroraLayerComputeThreadGroupSize = 8U;
inline constexpr std::uint32_t auroraHemisphereMapDimensionPixels = 128U;
inline constexpr std::uint32_t auroraHemisphereComputeThreadGroupSize = 8U;
inline constexpr std::uint32_t auroraIrradianceLobeCount = 5U;
inline constexpr std::uint32_t auroraIrradianceLobesBufferByteSize = auroraIrradianceLobeCount * 16U;

// Skip surface aurora/airglow compute dispatches completely in daylight (sun > +1.1 degrees above horizon) for 0.00 ms
// daytime cost while preserving full smooth onset across civil/nautical twilight.
inline constexpr float auroraDaytimeSkipSolarZenithCosine = 0.02f;

inline constexpr SDL_GPUTextureFormat auroraRadianceTextureFormat = filmicPostProcess::hdrSceneTextureFormat;
inline constexpr std::size_t auroraRadianceTextureBytesPerTexel = filmicPostProcess::hdrSceneTextureBytesPerTexel;

inline constexpr terrain::EmbeddedComputePipelineSpecification auroraLayerBakePipelineSpecification{
    .resourcePath = "shader/aurora-airglow/BakeAuroraAirglowLayer.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = auroraLayerComputeThreadGroupSize,
    .threadCountY = auroraLayerComputeThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 2U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification auroraHemisphereBakePipelineSpecification{
    .resourcePath = "shader/aurora-airglow/BakeAuroraHemisphereRadiance.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = auroraHemisphereComputeThreadGroupSize,
    .threadCountY = auroraHemisphereComputeThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 0U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification auroraIrradianceReducePipelineSpecification{
    .resourcePath = "shader/aurora-airglow/ReduceAuroraDiffuseIrradiance.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 1U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 0U,
    .uniformBufferCount = 1U,
    .threadCountX = auroraHemisphereComputeThreadGroupSize,
    .threadCountY = auroraHemisphereComputeThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 1U,
};

// Resolves half-resolution screen-space aurora/airglow target dimensions capped at 640x360 to preserve aspect ratio
// and keep polar night GPU cost well under 0.25 ms across Retina and 4K displays.
[[nodiscard]] constexpr std::pair<std::uint32_t, std::uint32_t> resolveAuroraLayerDimensions(
    std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels) noexcept {
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U) {
        return {auroraLayerMaximumWidthPixels, auroraLayerMaximumHeightPixels};
    }
    std::uint32_t targetWidth = std::max(1U, (viewportWidthPixels + 1U) / 2U);
    std::uint32_t targetHeight = std::max(1U, (viewportHeightPixels + 1U) / 2U);
    if (targetWidth > auroraLayerMaximumWidthPixels) {
        targetHeight = std::max(
            1U, static_cast<std::uint32_t>(
                    (static_cast<std::uint64_t>(targetHeight) * auroraLayerMaximumWidthPixels + targetWidth / 2U) /
                    targetWidth));
        targetWidth = auroraLayerMaximumWidthPixels;
    }
    if (targetHeight > auroraLayerMaximumHeightPixels) {
        targetWidth = std::max(
            1U, static_cast<std::uint32_t>(
                    (static_cast<std::uint64_t>(targetWidth) * auroraLayerMaximumHeightPixels + targetHeight / 2U) /
                    targetHeight));
        targetHeight = auroraLayerMaximumHeightPixels;
    }
    return {std::max(1U, targetWidth), std::max(1U, targetHeight)};
}

} // namespace derivean::render::auroraAirglow
