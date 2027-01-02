// Cohesive Reversed-Z Hi-Z occlusion pyramid resource helper (281 lines): owns mip-chain creation/release,
// Render-Graph transient scratch-buffer binding, depth-pyramid downsample dispatches, and world-anchored reprojection.
#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/HierarchicalDepthPyramidResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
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
    for (SDL_GPUTexture*& dummyTexture : resources.dummyOutputTextures) {
        device::releaseTextureIfValid(device, dummyTexture);
    }
    if (device != nullptr) {
        if (resources.ownsScratchDepthBufferA && resources.scratchDepthBufferA != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.scratchDepthBufferA);
        }
        if (resources.ownsScratchDepthBufferB && resources.scratchDepthBufferB != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.scratchDepthBufferB);
        }
    }
    resources = {};
}

[[nodiscard]] inline bool ensureHiZPyramidResourcesAllocated(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                             std::uint32_t heightPixels,
                                                             HierarchicalDepthPyramidResources& resources,
                                                             SDL_GPUBuffer* externalScratchBufferA = nullptr,
                                                             SDL_GPUBuffer* externalScratchBufferB = nullptr) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(widthPixels, heightPixels, externalScratchBufferA, externalScratchBufferB)) {
        return true;
    }

    const std::uint32_t mipCount = computeHiZPyramidMipCount(widthPixels, heightPixels);
    const auto reduceDimensionFour = [](std::uint32_t extent) noexcept {
        for (int step = 0; step < 4; ++step) {
            extent = extent > 1U ? (extent / 2U) : 1U;
        }
        return extent;
    };
    const std::uint32_t mip4Width = reduceDimensionFour(widthPixels);
    const std::uint32_t mip4Height = reduceDimensionFour(heightPixels);
    const std::uint32_t mip8Width = reduceDimensionFour(mip4Width);
    const std::uint32_t mip8Height = reduceDimensionFour(mip4Height);
    const std::uint32_t scratchABytes = std::max(16U, mip4Width * mip4Height * 4U);
    const std::uint32_t scratchBBytes = std::max(16U, mip8Width * mip8Height * 4U);

    const bool pyramidMatches = resources.pyramidTexture != nullptr && resources.dummyOutputTextures[0U] != nullptr &&
                                resources.widthPixels == widthPixels && resources.heightPixels == heightPixels &&
                                resources.mipCount == mipCount;
    if (!pyramidMatches) {
        releaseHiZPyramidResources(device, resources);
        constexpr SDL_GPUTextureUsageFlags pyramidUsage =
            SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
        constexpr SDL_GPUTextureUsageFlags dummyUsage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
        resources.pyramidTexture = device::createTexture2d(device, widthPixels, heightPixels,
                                                           SDL_GPU_TEXTUREFORMAT_R32_FLOAT, pyramidUsage, mipCount);
        bool dummiesCreated = true;
        for (SDL_GPUTexture*& dummyTexture : resources.dummyOutputTextures) {
            dummyTexture = device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, dummyUsage, 1U);
            dummiesCreated &= (dummyTexture != nullptr);
        }
        if (resources.pyramidTexture == nullptr || !dummiesCreated) {
            releaseHiZPyramidResources(device, resources);
            return false;
        }
        resources.widthPixels = widthPixels;
        resources.heightPixels = heightPixels;
        resources.mipCount = mipCount;
    }

    constexpr SDL_GPUBufferUsageFlags scratchBufferUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    if (externalScratchBufferA != nullptr) {
        if (resources.ownsScratchDepthBufferA && resources.scratchDepthBufferA != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.scratchDepthBufferA);
        }
        resources.scratchDepthBufferA = externalScratchBufferA;
        resources.ownsScratchDepthBufferA = false;
    } else if (!resources.ownsScratchDepthBufferA || resources.scratchDepthBufferA == nullptr) {
        const SDL_GPUBufferCreateInfo scratchBufferADescription{scratchBufferUsage, scratchABytes, 0U};
        resources.scratchDepthBufferA = SDL_CreateGPUBuffer(device, &scratchBufferADescription);
        resources.ownsScratchDepthBufferA = resources.scratchDepthBufferA != nullptr;
    }

    if (externalScratchBufferB != nullptr) {
        if (resources.ownsScratchDepthBufferB && resources.scratchDepthBufferB != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.scratchDepthBufferB);
        }
        resources.scratchDepthBufferB = externalScratchBufferB;
        resources.ownsScratchDepthBufferB = false;
    } else if (!resources.ownsScratchDepthBufferB || resources.scratchDepthBufferB == nullptr) {
        const SDL_GPUBufferCreateInfo scratchBufferBDescription{scratchBufferUsage, scratchBBytes, 0U};
        resources.scratchDepthBufferB = SDL_CreateGPUBuffer(device, &scratchBufferBDescription);
        resources.ownsScratchDepthBufferB = resources.scratchDepthBufferB != nullptr;
    }

    if (resources.scratchDepthBufferA == nullptr || resources.scratchDepthBufferB == nullptr) {
        releaseHiZPyramidResources(device, resources);
        return false;
    }
    resources.scratchBufferABytes = scratchABytes;
    resources.scratchBufferBBytes = scratchBBytes;
    return true;
}

[[nodiscard]] inline bool recordHiZPyramidBuildPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                      SDL_GPUBuffer* visibilityDepthBuffer,
                                                      SDL_GPUComputePipeline* multiMipPipeline,
                                                      HierarchicalDepthPyramidResources& resources) noexcept {
    if (commandBuffer == nullptr || visibilityDepthBuffer == nullptr || multiMipPipeline == nullptr ||
        resources.pyramidTexture == nullptr || resources.scratchDepthBufferA == nullptr ||
        resources.scratchDepthBufferB == nullptr) {
        return false;
    }
    const auto started = std::chrono::steady_clock::now();

    std::uint32_t currentBaseMip = 0U;
    std::uint32_t currentSourceWidth = resources.widthPixels;
    std::uint32_t currentSourceHeight = resources.heightPixels;
    SDL_GPUBuffer* currentSourceBuffer = visibilityDepthBuffer;
    std::uint32_t passIndex = 0U;

    while (passIndex == 0U || currentBaseMip + 1U < resources.mipCount) {
        const bool writeBaseMip = (passIndex == 0U);
        const std::uint32_t remainingMips =
            (resources.mipCount > currentBaseMip + 1U) ? (resources.mipCount - (currentBaseMip + 1U)) : 0U;
        const std::uint32_t mipLevelsToEmit = std::min(remainingMips, 4U);

        const std::uint32_t width1 = std::max(1U, currentSourceWidth / 2U);
        const std::uint32_t height1 = std::max(1U, currentSourceHeight / 2U);
        const std::uint32_t width2 = std::max(1U, width1 / 2U);
        const std::uint32_t height2 = std::max(1U, height1 / 2U);
        const std::uint32_t width3 = std::max(1U, width2 / 2U);
        const std::uint32_t height3 = std::max(1U, height2 / 2U);
        const std::uint32_t width4 = std::max(1U, width3 / 2U);
        const std::uint32_t height4 = std::max(1U, height3 / 2U);

        const bool hasNextPass = (currentBaseMip + mipLevelsToEmit + 1U) < resources.mipCount;
        SDL_GPUBuffer* nextScratchBuffer =
            (passIndex & 1U) == 0U ? resources.scratchDepthBufferA : resources.scratchDepthBufferB;

        const auto makeMipOrDummyBinding = [&](bool usePyramid, std::uint32_t mipLevel,
                                               std::uint32_t dummyIndex) noexcept {
            return SDL_GPUStorageTextureReadWriteBinding{
                .texture = usePyramid ? resources.pyramidTexture : resources.dummyOutputTextures[dummyIndex],
                .mip_level = usePyramid ? mipLevel : 0U,
                .layer = 0U,
                .cycle = false,
            };
        };
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 5U> textureBindings{{
            makeMipOrDummyBinding(writeBaseMip, 0U, 0U),
            makeMipOrDummyBinding(mipLevelsToEmit >= 1U, currentBaseMip + 1U, 1U),
            makeMipOrDummyBinding(mipLevelsToEmit >= 2U, currentBaseMip + 2U, 2U),
            makeMipOrDummyBinding(mipLevelsToEmit >= 3U, currentBaseMip + 3U, 3U),
            // Slot 4 only uses dummy[0] when writeBaseMip is false (passIndex > 0 -> slot 0 uses dummy[0] ONLY when
            // writeBaseMip is false, so guard against slot0/slot4 dummy collision by using mip0/dummy cleanly!).
            makeMipOrDummyBinding(mipLevelsToEmit >= 4U, currentBaseMip + 4U, writeBaseMip ? 0U : 3U),
        }};
        // Note: when !writeBaseMip && mipLevelsToEmit < 4, slot 0 uses dummy[0], slots 1..3 use pyramid or dummy[1..3].
        // To ensure 100% distinct textures even if mipLevelsToEmit == 0 on pass > 0 (impossible since loop terminates),
        // slot 4 only needs a dummy when mipLevelsToEmit <= 3: when mipLevelsToEmit == 3, slot 3 uses pyramid (not
        // dummy[3]), so dummy[3] is free! When mipLevelsToEmit == 2, slot 2 uses pyramid and dummy[2] is free!
        std::array<SDL_GPUStorageTextureReadWriteBinding, 5U> safeTextureBindings = textureBindings;
        if (!writeBaseMip && mipLevelsToEmit < 4U) {
            std::uint32_t nextDummy = 0U;
            safeTextureBindings[0U] = makeMipOrDummyBinding(false, 0U, nextDummy++);
            for (std::uint32_t slot = 1U; slot <= 4U; ++slot) {
                if (mipLevelsToEmit >= slot) {
                    safeTextureBindings[slot] = makeMipOrDummyBinding(true, currentBaseMip + slot, 0U);
                } else {
                    safeTextureBindings[slot] = makeMipOrDummyBinding(false, 0U, nextDummy++);
                }
            }
        }
        const SDL_GPUStorageBufferReadWriteBinding scratchWriteBinding{
            .buffer = nextScratchBuffer,
            .cycle = false,
        };
        SDL_GPUComputePass* computePass =
            SDL_BeginGPUComputePass(commandBuffer, safeTextureBindings.data(), 5U, &scratchWriteBinding, 1U);
        if (computePass == nullptr) {
            return false;
        }
        const HierarchicalDepthMultiMipUniforms uniforms{
            .sourceDimensionsAndOptions = {currentSourceWidth, currentSourceHeight, writeBaseMip ? 1U : 0U,
                                           mipLevelsToEmit},
            .destinationDimensions12 = {width1, height1, width2, height2},
            .destinationDimensions34 = {width3, height3, width4, height4},
            .scratchOptionsAndReserved = {hasNextPass ? 1U : 0U, 0U, 0U, 0U},
        };
        SDL_BindGPUComputePipeline(computePass, multiMipPipeline);
        SDL_BindGPUComputeStorageBuffers(computePass, 0U, &currentSourceBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(computePass, width4, height4, 1U);
        SDL_EndGPUComputePass(computePass);

        if (!hasNextPass) {
            break;
        }
        currentBaseMip += mipLevelsToEmit;
        currentSourceWidth = width4;
        currentSourceHeight = height4;
        currentSourceBuffer = nextScratchBuffer;
        ++passIndex;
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
         (currentViewport->w > 0 && currentViewport->h > 0 && resources.previousViewport->x == currentViewport->x &&
          resources.previousViewport->y == currentViewport->y && resources.previousViewport->w == currentViewport->w &&
          resources.previousViewport->h == currentViewport->h));
    if (!sameViewport) {
        return false;
    }
    // Disable temporal Hi-Z reuse cleanly on teleports (> 80 m jump) or rapid camera snaps (< 0.88 look alignment, ~28
    // deg) so camera cuts never suffer false occlusion popping.
    const float eyeJumpMeters = glm::length(currentEyeProjectedMeters - resources.previousEyeProjectedMeters);
    const float lookAlignment =
        glm::dot(glm::normalize(currentCameraLookUnit), glm::normalize(resources.previousCameraLookUnit));
    return eyeJumpMeters <= 80.0f && lookAlignment >= 0.88f;
}

[[nodiscard]] inline float computeTemporalHiZGuardBandPixels(const glm::vec3& currentEyeProjectedMeters,
                                                             const glm::vec3& previousEyeProjectedMeters,
                                                             const glm::vec3& currentCameraLookUnit,
                                                             const glm::vec3& previousCameraLookUnit,
                                                             std::uint32_t viewportHeightPixels,
                                                             float& eyeDisplacementMetersOut) noexcept {
    eyeDisplacementMetersOut = glm::length(currentEyeProjectedMeters - previousEyeProjectedMeters);
    const float lookAlignment = std::clamp(glm::dot(currentCameraLookUnit, previousCameraLookUnit), -1.0f, 1.0f);
    const float rotationRadians = std::acos(lookAlignment);
    return std::clamp(6.0f + eyeDisplacementMetersOut * 4.0f +
                          rotationRadians * static_cast<float>(viewportHeightPixels) * 1.15f,
                      6.0f, 96.0f);
}

} // namespace derivean::render::visibilityBuffer::detail
