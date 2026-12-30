#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/HierarchicalDepthPyramidResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::visibilityBuffer::detail {

[[nodiscard]] constexpr std::uint32_t computeHiZPyramidMipCount(std::uint32_t widthPixels,
                                                                std::uint32_t heightPixels) noexcept {
    const std::uint32_t maximumExtent = std::max(widthPixels, heightPixels);
    return maximumExtent > 0U ? static_cast<std::uint32_t>(std::bit_width(maximumExtent)) : 1U;
}

inline void releaseHiZPyramidResources(SDL_GPUDevice* device, HierarchicalDepthPyramidResources& resources) noexcept {
    device::releaseTextureIfValid(device, resources.pyramidTexture);
    device::releaseTextureIfValid(device, resources.pingScratchTexture);
    device::releaseTextureIfValid(device, resources.pongScratchTexture);
    resources = {};
}

[[nodiscard]] inline bool ensureHiZPyramidResourcesAllocated(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                             std::uint32_t heightPixels,
                                                             HierarchicalDepthPyramidResources& resources) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(widthPixels, heightPixels)) {
        return true;
    }
    releaseHiZPyramidResources(device, resources);

    const std::uint32_t mipCount = computeHiZPyramidMipCount(widthPixels, heightPixels);
    const std::uint32_t pingWidth = std::max(1U, widthPixels / 2U);
    const std::uint32_t pingHeight = std::max(1U, heightPixels / 2U);
    const std::uint32_t pongWidth = std::max(1U, pingWidth / 2U);
    const std::uint32_t pongHeight = std::max(1U, pingHeight / 2U);

    constexpr SDL_GPUTextureUsageFlags pyramidUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags scratchUsage =
        SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;

    resources.pyramidTexture = device::createTexture2d(device, widthPixels, heightPixels,
                                                       SDL_GPU_TEXTUREFORMAT_R32_FLOAT, pyramidUsage, mipCount);
    resources.pingScratchTexture =
        device::createTexture2d(device, pingWidth, pingHeight, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, scratchUsage, 1U);
    resources.pongScratchTexture =
        device::createTexture2d(device, pongWidth, pongHeight, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, scratchUsage, 1U);
    if (resources.pyramidTexture == nullptr || resources.pingScratchTexture == nullptr ||
        resources.pongScratchTexture == nullptr) {
        releaseHiZPyramidResources(device, resources);
        return false;
    }
    resources.widthPixels = widthPixels;
    resources.heightPixels = heightPixels;
    resources.mipCount = mipCount;
    return true;
}

[[nodiscard]] inline bool recordHiZPyramidBuildPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                      SDL_GPUBuffer* visibilityDepthBuffer,
                                                      SDL_GPUComputePipeline* basePipeline,
                                                      SDL_GPUComputePipeline* mip1FromDepthPipeline,
                                                      SDL_GPUComputePipeline* downsampleMipPipeline,
                                                      HierarchicalDepthPyramidResources& resources) noexcept {
    if (commandBuffer == nullptr || visibilityDepthBuffer == nullptr || basePipeline == nullptr ||
        mip1FromDepthPipeline == nullptr || downsampleMipPipeline == nullptr || resources.pyramidTexture == nullptr ||
        resources.pingScratchTexture == nullptr || resources.pongScratchTexture == nullptr) {
        return false;
    }
    const auto started = std::chrono::steady_clock::now();
    const auto groupsFor = [](std::uint32_t extent) noexcept {
        return (extent + visibilityComputeThreadGroupSize - 1U) / visibilityComputeThreadGroupSize;
    };

    // Mip 0: visibilityDepthBuffer -> pyramid mip 0 (always cycle = false to preserve mip chain cleanly).
    {
        const SDL_GPUStorageTextureReadWriteBinding mip0Binding{
            .texture = resources.pyramidTexture, .mip_level = 0U, .layer = 0U, .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, &mip0Binding, 1U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        const HierarchicalDepthBuildUniforms uniforms{
            .sourceAndDestinationDimensions = {resources.widthPixels, resources.heightPixels, resources.widthPixels,
                                               resources.heightPixels},
            .buildOptionsAndReserved = {0U, 0U, 0U, 0U},
        };
        SDL_BindGPUComputePipeline(pass, basePipeline);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &visibilityDepthBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(pass, groupsFor(resources.widthPixels), groupsFor(resources.heightPixels), 1U);
        SDL_EndGPUComputePass(pass);
    }

    if (resources.mipCount > 1U) {
        const std::uint32_t mip1Width = std::max(1U, resources.widthPixels / 2U);
        const std::uint32_t mip1Height = std::max(1U, resources.heightPixels / 2U);
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> mip1Bindings{{
            {.texture = resources.pyramidTexture, .mip_level = 1U, .layer = 0U, .cycle = false},
            {.texture = resources.pingScratchTexture, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, mip1Bindings.data(), 2U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        const HierarchicalDepthBuildUniforms uniforms{
            .sourceAndDestinationDimensions = {resources.widthPixels, resources.heightPixels, mip1Width, mip1Height},
            .buildOptionsAndReserved = {resources.mipCount > 2U ? 1U : 0U, 0U, 0U, 0U},
        };
        SDL_BindGPUComputePipeline(pass, mip1FromDepthPipeline);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &visibilityDepthBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(pass, groupsFor(mip1Width), groupsFor(mip1Height), 1U);
        SDL_EndGPUComputePass(pass);

        std::uint32_t sourceWidth = mip1Width;
        std::uint32_t sourceHeight = mip1Height;
        for (std::uint32_t mipLevel = 2U; mipLevel < resources.mipCount; ++mipLevel) {
            const std::uint32_t destinationWidth = std::max(1U, sourceWidth / 2U);
            const std::uint32_t destinationHeight = std::max(1U, sourceHeight / 2U);
            const bool readFromPing = (mipLevel & 1U) == 0U;
            SDL_GPUTexture* sourceScratch = readFromPing ? resources.pingScratchTexture : resources.pongScratchTexture;
            SDL_GPUTexture* destinationScratch =
                readFromPing ? resources.pongScratchTexture : resources.pingScratchTexture;
            const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> mipBindings{{
                {.texture = resources.pyramidTexture, .mip_level = mipLevel, .layer = 0U, .cycle = false},
                {.texture = destinationScratch, .mip_level = 0U, .layer = 0U, .cycle = false},
            }};
            SDL_GPUComputePass* mipPass = SDL_BeginGPUComputePass(commandBuffer, mipBindings.data(), 2U, nullptr, 0U);
            if (mipPass == nullptr) {
                return false;
            }
            const HierarchicalDepthBuildUniforms mipUniforms{
                .sourceAndDestinationDimensions = {sourceWidth, sourceHeight, destinationWidth, destinationHeight},
                .buildOptionsAndReserved = {(mipLevel + 1U < resources.mipCount) ? 1U : 0U, 0U, 0U, 0U},
            };
            SDL_BindGPUComputePipeline(mipPass, downsampleMipPipeline);
            SDL_BindGPUComputeStorageTextures(mipPass, 0U, &sourceScratch, 1U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &mipUniforms, sizeof(mipUniforms));
            SDL_DispatchGPUCompute(mipPass, groupsFor(destinationWidth), groupsFor(destinationHeight), 1U);
            SDL_EndGPUComputePass(mipPass);

            sourceWidth = destinationWidth;
            sourceHeight = destinationHeight;
        }
    }

    resources.lastBuildEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

[[nodiscard]] inline bool isPreviousHiZReusableForCamera(const HierarchicalDepthPyramidResources& resources,
                                                         const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                         const glm::vec3& currentEyeProjectedMeters,
                                                         const glm::vec3& currentCameraLookUnit,
                                                         const std::optional<SDL_Rect>& currentViewport,
                                                         std::uint32_t targetWidthPixels,
                                                         std::uint32_t targetHeightPixels) noexcept {
    if (!resources.hasValidPreviousFrame || resources.pyramidTexture == nullptr ||
        resources.widthPixels != targetWidthPixels || resources.heightPixels != targetHeightPixels) {
        return false;
    }
    if (!resources.previousFrameIdentity.initialized ||
        !resources.previousFrameIdentity.matchesChartFrame(currentFrameIdentity) ||
        resources.previousFrameIdentity.liveOverlayRevision != currentFrameIdentity.liveOverlayRevision) {
        return false;
    }
    const bool sameViewport =
        (resources.previousViewport.has_value() == currentViewport.has_value()) &&
        (!currentViewport.has_value() ||
         (resources.previousViewport->x == currentViewport->x && resources.previousViewport->y == currentViewport->y &&
          resources.previousViewport->w == currentViewport->w && resources.previousViewport->h == currentViewport->h));
    if (!sameViewport) {
        return false;
    }
    // Disable temporal Hi-Z reuse cleanly on teleports (> 250 m jump) or rapid camera snaps (< 0.70 look alignment).
    const float eyeJumpMeters = glm::length(currentEyeProjectedMeters - resources.previousEyeProjectedMeters);
    const float lookAlignment =
        glm::dot(glm::normalize(currentCameraLookUnit), glm::normalize(resources.previousCameraLookUnit));
    return eyeJumpMeters <= 250.0f && lookAlignment >= 0.70f;
}

} // namespace derivean::render::visibilityBuffer::detail
