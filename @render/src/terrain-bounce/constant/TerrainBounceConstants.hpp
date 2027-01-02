#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::terrainBounce {

inline constexpr std::uint32_t terrainBounceMapResolutionTexels = 64U;
inline constexpr std::uint32_t terrainBounceMapThreadGroupSize = 8U;
inline constexpr float terrainBounceHalfExtentMeters = 32768.0f;
inline constexpr float terrainBounceFullExtentMeters = 2.0f * terrainBounceHalfExtentMeters;
inline constexpr float terrainBounceTexelSpacingMeters =
    terrainBounceFullExtentMeters / static_cast<float>(terrainBounceMapResolutionTexels);
inline constexpr std::uint32_t terrainBounceMaximumThermalPlumes = 8U;
inline constexpr SDL_GPUTextureFormat terrainBounceTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t terrainBounceBytesPerTexel = 8U;

inline constexpr terrain::EmbeddedComputePipelineSpecification bakeTerrainBounceRadiancePipelineSpecification{
    .resourcePath = "shader/terrain-bounce/BakeTerrainBounceRadianceMap.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = terrainBounceMapThreadGroupSize,
    .threadCountY = terrainBounceMapThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 2U,
};

} // namespace derivean::render::terrainBounce
