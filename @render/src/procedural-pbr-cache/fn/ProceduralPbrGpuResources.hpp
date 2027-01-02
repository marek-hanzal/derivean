#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrBakeUniforms.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrDownsampleUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::proceduralPbrCache::detail {

struct ProceduralPbrGpuResourceBundle {
    SDL_GPUTexture* albedoHeightArrayTexture = nullptr;
    SDL_GPUTexture* normalRoughnessOcclusionArrayTexture = nullptr;
    std::array<SDL_GPUTexture*, 6U> dummyMipArrayTextures{};
    SDL_GPUBuffer* mipScratchBufferA = nullptr;
    SDL_GPUBuffer* mipScratchBufferB = nullptr;
    SDL_GPUSampler* trilinearAnisotropicRepeatSampler = nullptr;
    SDL_GPUComputePipeline* bakeSurfaceTilePipeline = nullptr;
    SDL_GPUComputePipeline* downsampleMipsPipeline = nullptr;
    std::size_t allocatedGpuBytes = 0U;
};

inline void releaseProceduralPbrGpuResources(SDL_GPUDevice* device,
                                             ProceduralPbrGpuResourceBundle& resources) noexcept {
    if (device != nullptr) {
        if (resources.albedoHeightArrayTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.albedoHeightArrayTexture);
        }
        if (resources.normalRoughnessOcclusionArrayTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.normalRoughnessOcclusionArrayTexture);
        }
        for (SDL_GPUTexture*& dummyTexture : resources.dummyMipArrayTextures) {
            if (dummyTexture != nullptr) {
                SDL_ReleaseGPUTexture(device, dummyTexture);
                dummyTexture = nullptr;
            }
        }
        if (resources.mipScratchBufferA != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.mipScratchBufferA);
        }
        if (resources.mipScratchBufferB != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.mipScratchBufferB);
        }
        if (resources.trilinearAnisotropicRepeatSampler != nullptr) {
            SDL_ReleaseGPUSampler(device, resources.trilinearAnisotropicRepeatSampler);
        }
    }
    resources = {};
}

[[nodiscard]] inline bool initializeProceduralPbrGpuResources(const device::GraphicsDevice& graphicsDevice,
                                                              ProceduralPbrGpuResourceBundle& resourcesOut) noexcept {
    resourcesOut = {};
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    if (device == nullptr) {
        return false;
    }

    constexpr SDL_GPUTextureUsageFlags arrayUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    const SDL_GPUTextureCreateInfo arrayDescription{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = arrayUsage,
        .width = proceduralPbrTileResolution,
        .height = proceduralPbrTileResolution,
        .layer_count_or_depth = proceduralPbrSlotCapacity,
        .num_levels = proceduralPbrMipLevelCount,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    resourcesOut.albedoHeightArrayTexture = SDL_CreateGPUTexture(device, &arrayDescription);
    resourcesOut.normalRoughnessOcclusionArrayTexture = SDL_CreateGPUTexture(device, &arrayDescription);

    const SDL_GPUTextureCreateInfo dummyDescription{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    bool dummiesValid = true;
    for (SDL_GPUTexture*& dummyTexture : resourcesOut.dummyMipArrayTextures) {
        dummyTexture = SDL_CreateGPUTexture(device, &dummyDescription);
        dummiesValid &= (dummyTexture != nullptr);
    }

    constexpr SDL_GPUBufferUsageFlags scratchUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    const SDL_GPUBufferCreateInfo scratchADescription{scratchUsage, proceduralPbrScratchBufferABytes, 0U};
    const SDL_GPUBufferCreateInfo scratchBDescription{scratchUsage, proceduralPbrScratchBufferBBytes, 0U};
    resourcesOut.mipScratchBufferA = SDL_CreateGPUBuffer(device, &scratchADescription);
    resourcesOut.mipScratchBufferB = SDL_CreateGPUBuffer(device, &scratchBDescription);

    SDL_GPUSamplerCreateInfo samplerDescription{};
    samplerDescription.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerDescription.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_LINEAR;
    samplerDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.mip_lod_bias = 0.0f;
    samplerDescription.max_anisotropy = 8.0f;
    samplerDescription.min_lod = 0.0f;
    samplerDescription.max_lod = static_cast<float>(proceduralPbrMipLevelCount - 1U);
    samplerDescription.enable_anisotropy = true;
    resourcesOut.trilinearAnisotropicRepeatSampler = SDL_CreateGPUSampler(device, &samplerDescription);

    resourcesOut.bakeSurfaceTilePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/procedural-pbr-cache/BakeProceduralPbrSurfaceTile.comp",
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 6U,
        .uniformBufferCount = 1U,
        .threadCountX = proceduralPbrBakeThreadGroupSize,
        .threadCountY = proceduralPbrBakeThreadGroupSize,
        .threadCountZ = 1U,
    });
    resourcesOut.downsampleMipsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/procedural-pbr-cache/DownsampleProceduralPbrMips.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 8U,
        .uniformBufferCount = 1U,
        .threadCountX = proceduralPbrDownsampleThreadGroupSize,
        .threadCountY = proceduralPbrDownsampleThreadGroupSize,
        .threadCountZ = 1U,
    });

    const bool allReady = resourcesOut.albedoHeightArrayTexture != nullptr &&
                          resourcesOut.normalRoughnessOcclusionArrayTexture != nullptr && dummiesValid &&
                          resourcesOut.mipScratchBufferA != nullptr && resourcesOut.mipScratchBufferB != nullptr &&
                          resourcesOut.trilinearAnisotropicRepeatSampler != nullptr &&
                          resourcesOut.bakeSurfaceTilePipeline != nullptr &&
                          resourcesOut.downsampleMipsPipeline != nullptr;
    if (!allReady) {
        releaseProceduralPbrGpuResources(device, resourcesOut);
        return false;
    }

    constexpr std::size_t textureArraysBytes =
        static_cast<std::size_t>(proceduralPbrFullMipChainTexelsPerSlice) * 4ULL * 2ULL * proceduralPbrSlotCapacity;
    constexpr std::size_t dummyBytes = 6ULL * 4ULL;
    resourcesOut.allocatedGpuBytes =
        textureArraysBytes + dummyBytes + proceduralPbrScratchBufferABytes + proceduralPbrScratchBufferBBytes;
    return true;
}

[[nodiscard]] inline bool recordSingleProceduralPbrSlotBakeAndMipChain(
    SDL_GPUCommandBuffer* commandBuffer, const ProceduralPbrGpuResourceBundle& resources, std::uint32_t slotIndex,
    const ProceduralPbrBakeUniforms& bakeUniforms) noexcept {
    if (commandBuffer == nullptr || slotIndex >= proceduralPbrSlotCapacity ||
        resources.bakeSurfaceTilePipeline == nullptr || resources.downsampleMipsPipeline == nullptr) {
        return false;
    }

    // Pass 1: Synthesize seamless 512x512 Mip 0 + Toksvig Mip 1 (256) + Toksvig Mip 2 (128) and export Mip 2 to
    // scratchA.
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 6U> passOneOutputs{{
        {resources.albedoHeightArrayTexture, 0U, slotIndex, false, 0U, 0U, 0U},
        {resources.normalRoughnessOcclusionArrayTexture, 0U, slotIndex, false, 0U, 0U, 0U},
        {resources.albedoHeightArrayTexture, 1U, slotIndex, false, 0U, 0U, 0U},
        {resources.normalRoughnessOcclusionArrayTexture, 1U, slotIndex, false, 0U, 0U, 0U},
        {resources.albedoHeightArrayTexture, 2U, slotIndex, false, 0U, 0U, 0U},
        {resources.normalRoughnessOcclusionArrayTexture, 2U, slotIndex, false, 0U, 0U, 0U},
    }};
    const SDL_GPUStorageBufferReadWriteBinding passOneScratchWrite{resources.mipScratchBufferA, false, 0U, 0U, 0U};
    SDL_GPUComputePass* passOne =
        SDL_BeginGPUComputePass(commandBuffer, passOneOutputs.data(), 6U, &passOneScratchWrite, 1U);
    if (passOne == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(passOne, resources.bakeSurfaceTilePipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &bakeUniforms, sizeof(bakeUniforms));
    const std::uint32_t passOneGroups = proceduralPbrTileResolution / proceduralPbrBakeThreadGroupSize;
    SDL_DispatchGPUCompute(passOne, passOneGroups, passOneGroups, 1U);
    SDL_EndGPUComputePass(passOne);

    // Helper for Passes 2 and 3: emit 1..4 Toksvig-filtered mip levels from scratch buffer with zero aliasing.
    const auto dispatchDownsampleStage = [&](SDL_GPUBuffer* sourceScratch, SDL_GPUBuffer* destinationScratch,
                                             std::uint32_t sourceExtent, std::uint32_t baseMipLevel,
                                             std::uint32_t mipLevelsToEmit, bool writeNextScratch) noexcept {
        const auto bindMipOrDummy = [&](std::uint32_t relativeLevel, bool isNormalArray,
                                        std::uint32_t dummyIndex) noexcept {
            const bool active = relativeLevel < mipLevelsToEmit;
            SDL_GPUTexture* targetTexture = active ? (isNormalArray ? resources.normalRoughnessOcclusionArrayTexture
                                                                    : resources.albedoHeightArrayTexture)
                                                   : resources.dummyMipArrayTextures[dummyIndex];
            return SDL_GPUStorageTextureReadWriteBinding{targetTexture,
                                                         active ? (baseMipLevel + relativeLevel) : 0U,
                                                         active ? slotIndex : 0U,
                                                         false,
                                                         0U,
                                                         0U,
                                                         0U};
        };
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 8U> stageOutputs{{
            bindMipOrDummy(0U, false, 0U),
            bindMipOrDummy(0U, true, 1U),
            bindMipOrDummy(1U, false, 0U),
            bindMipOrDummy(1U, true, 1U),
            bindMipOrDummy(2U, false, 2U),
            bindMipOrDummy(2U, true, 3U),
            bindMipOrDummy(3U, false, 4U),
            bindMipOrDummy(3U, true, 5U),
        }};
        const SDL_GPUStorageBufferReadWriteBinding stageScratchWrite{destinationScratch, false, 0U, 0U, 0U};
        SDL_GPUComputePass* stagePass =
            SDL_BeginGPUComputePass(commandBuffer, stageOutputs.data(), 8U, &stageScratchWrite, 1U);
        if (stagePass == nullptr) {
            return false;
        }
        const std::uint32_t firstExtent = std::max(1U, sourceExtent >> 1U);
        const std::uint32_t secondExtent = std::max(1U, firstExtent >> 1U);
        const std::uint32_t thirdExtent = std::max(1U, secondExtent >> 1U);
        const std::uint32_t fourthExtent = std::max(1U, thirdExtent >> 1U);
        const ProceduralPbrDownsampleUniforms uniforms{
            .sourceExtentAndOptions = {sourceExtent, mipLevelsToEmit, writeNextScratch ? 1U : 0U, 0U},
            .destinationExtents = {firstExtent, secondExtent, thirdExtent, fourthExtent},
        };
        SDL_BindGPUComputePipeline(stagePass, resources.downsampleMipsPipeline);
        SDL_BindGPUComputeStorageBuffers(stagePass, 0U, &sourceScratch, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        const std::uint32_t groupCount = std::max(1U, (sourceExtent + proceduralPbrDownsampleThreadGroupSize - 1U) /
                                                          proceduralPbrDownsampleThreadGroupSize);
        SDL_DispatchGPUCompute(stagePass, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(stagePass);
        return true;
    };

    // Pass 2: 128 -> Mip 3 (64), Mip 4 (32), Mip 5 (16), Mip 6 (8) -> scratchB (8x8 = 2 KiB).
    // Pass 3: 8 -> Mip 7 (4), Mip 8 (2), Mip 9 (1) in a single 16x16 workgroup (dummy slots bound for unused level 3).
    return dispatchDownsampleStage(resources.mipScratchBufferA, resources.mipScratchBufferB, 128U, 3U, 4U, true) &&
           dispatchDownsampleStage(resources.mipScratchBufferB, resources.mipScratchBufferA, 8U, 7U, 3U, false);
}

} // namespace derivean::render::proceduralPbrCache::detail
