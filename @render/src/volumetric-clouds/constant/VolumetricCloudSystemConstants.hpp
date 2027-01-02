#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::volumetricClouds {

// Toroidal 3D GPU advection density/moisture grid: 192 x 192 x 32 fp16 (R16G16_FLOAT = 4.5 MiB x 2 = 9.0 MiB).
inline constexpr std::uint32_t volumetricCloudDensityGridWidthVoxels = 192U;
inline constexpr std::uint32_t volumetricCloudDensityGridDepthVoxels = 192U;
inline constexpr std::uint32_t volumetricCloudDensityGridHeightVoxels = 32U;
inline constexpr float volumetricCloudGridHalfExtentHorizontalMeters = 12288.0f;
inline constexpr float volumetricCloudGridFullExtentHorizontalMeters =
    2.0f * volumetricCloudGridHalfExtentHorizontalMeters;
inline constexpr float volumetricCloudDensityHorizontalVoxelMeters =
    volumetricCloudGridFullExtentHorizontalMeters / static_cast<float>(volumetricCloudDensityGridWidthVoxels);

// Toroidal 3D GPU airflow velocity/vorticity grid: 96 x 96 x 16 fp16 (RGBA16F = 1.125 MiB x 2 = 2.25 MiB).
inline constexpr std::uint32_t volumetricCloudVelocityGridWidthVoxels = 96U;
inline constexpr std::uint32_t volumetricCloudVelocityGridDepthVoxels = 96U;
inline constexpr std::uint32_t volumetricCloudVelocityGridHeightVoxels = 16U;
inline constexpr float volumetricCloudVelocityHorizontalVoxelMeters =
    volumetricCloudGridFullExtentHorizontalMeters / static_cast<float>(volumetricCloudVelocityGridWidthVoxels);

inline constexpr std::uint32_t volumetricCloudMaximumImpulses = 8U;
inline constexpr std::uint32_t volumetricCloudAdvectionThreadGroupSizeX = 8U;
inline constexpr std::uint32_t volumetricCloudAdvectionThreadGroupSizeY = 8U;
inline constexpr std::uint32_t volumetricCloudAdvectionThreadGroupSizeZ = 1U;

inline constexpr std::uint32_t volumetricCloudRaymarchThreadGroupSize = 8U;
inline constexpr std::uint32_t volumetricCloudTemporalBlockSizePixels = 4U;
inline constexpr std::uint32_t volumetricCloudTemporalCycleFrames =
    volumetricCloudTemporalBlockSizePixels * volumetricCloudTemporalBlockSizePixels;

inline constexpr SDL_GPUTextureFormat volumetricCloudDensityGridFormat = SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT;
inline constexpr std::size_t volumetricCloudDensityGridBytesPerVoxel = 4U;
inline constexpr SDL_GPUTextureFormat volumetricCloudVelocityGridFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t volumetricCloudVelocityGridBytesPerVoxel = 8U;

inline constexpr terrain::EmbeddedComputePipelineSpecification stepVolumetricCloudVelocityPipelineSpecification{
    .resourcePath = "shader/volumetric-clouds/StepVolumetricCloudVelocity.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = volumetricCloudAdvectionThreadGroupSizeX,
    .threadCountY = volumetricCloudAdvectionThreadGroupSizeY,
    .threadCountZ = volumetricCloudAdvectionThreadGroupSizeZ,
    .samplerCount = 2U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification stepVolumetricCloudAdvectionPipelineSpecification{
    .resourcePath = "shader/volumetric-clouds/StepVolumetricCloudAdvection.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = volumetricCloudAdvectionThreadGroupSizeX,
    .threadCountY = volumetricCloudAdvectionThreadGroupSizeY,
    .threadCountZ = volumetricCloudAdvectionThreadGroupSizeZ,
    .samplerCount = 3U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification raymarchSkyAndVolumetricCloudsPipelineSpecification{
    .resourcePath = "shader/volumetric-clouds/RaymarchSkyAndVolumetricClouds.comp",
    .readOnlyStorageBufferCount = 1U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 2U,
    .uniformBufferCount = 4U,
    .threadCountX = volumetricCloudRaymarchThreadGroupSize,
    .threadCountY = volumetricCloudRaymarchThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 4U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification
    resolveSkyAndVolumetricCloudsTemporalPipelineSpecification{
        .resourcePath = "shader/volumetric-clouds/ResolveSkyAndVolumetricCloudsTemporal.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 0U,
        .readOnlyStorageTextureCount = 0U,
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = volumetricCloudRaymarchThreadGroupSize,
        .threadCountY = volumetricCloudRaymarchThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 4U,
};

} // namespace derivean::render::volumetricClouds
