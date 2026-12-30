#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "device/fn/GpuStorageBufferHelpers.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>

namespace derivean::render::visibilityBuffer::detail {

struct VisibilityFallbackTextures {
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTexture3d = nullptr;
    SDL_GPUTexture* fallbackIndirectionTexture3d = nullptr;
    SDL_GPUBuffer* fallbackSparseSdfGridStateBuffer = nullptr;
    SDL_GPUTransferBuffer* fallbackUploadTransferBuffer = nullptr;
    bool initialized = false;
    bool pendingInitialization = false;

    [[nodiscard]] bool create(SDL_GPUDevice* device) noexcept {
        if (device == nullptr) {
            return false;
        }
        constexpr SDL_GPUTextureUsageFlags usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        fallbackColorTexture2d =
            archetypeFluid::createFluidTexture2d(device, 1U, 1U, archetypeFluid::archetypeFluidHdrColorFormat, usage);
        fallbackTexture2dArray =
            archetypeFluid::createFallbackFluidTexture2dArray(device, archetypeFluid::archetypeFluidHdrColorFormat);
        fallbackTexture3d =
            archetypeFluid::createFallbackFluidTexture3d(device, archetypeFluid::archetypeFluidHdrColorFormat);
        const SDL_GPUTextureCreateInfo indirectionInfo{
            .type = SDL_GPU_TEXTURETYPE_3D,
            .format = SDL_GPU_TEXTUREFORMAT_R32_UINT,
            .usage = SDL_GPU_TEXTUREUSAGE_GRAPHICS_STORAGE_READ,
            .width = 1U,
            .height = 1U,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        fallbackIndirectionTexture3d = SDL_CreateGPUTexture(device, &indirectionInfo);
        const SDL_GPUBufferCreateInfo gridBufferInfo{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(sparseSdf::SparseSdfGridUniforms)),
            .props = 0U,
        };
        fallbackSparseSdfGridStateBuffer = SDL_CreateGPUBuffer(device, &gridBufferInfo);
        const SDL_GPUTransferBufferCreateInfo uploadInfo{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
            .size = static_cast<std::uint32_t>(sizeof(sparseSdf::SparseSdfGridUniforms)),
            .props = 0U,
        };
        fallbackUploadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &uploadInfo);
        initialized = pendingInitialization = false;
        return fallbackColorTexture2d != nullptr && fallbackTexture2dArray != nullptr && fallbackTexture3d != nullptr &&
               fallbackIndirectionTexture3d != nullptr && fallbackSparseSdfGridStateBuffer != nullptr &&
               fallbackUploadTransferBuffer != nullptr;
    }

    [[nodiscard]] bool initializeOnce(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer) noexcept {
        if (initialized || pendingInitialization) {
            return true;
        }
        if (!archetypeFluid::clearSinglePixelFluidFallbackTexture(commandBuffer, fallbackColorTexture2d, 0.0f) ||
            !archetypeFluid::clearSinglePixelFluidFallbackTexture(commandBuffer, fallbackTexture2dArray, 1.0f) ||
            !archetypeFluid::clearSinglePixelFluidFallbackTexture(commandBuffer, fallbackTexture3d, 0.0f)) {
            return false;
        }
        if (void* mapped = SDL_MapGPUTransferBuffer(device, fallbackUploadTransferBuffer, true); mapped != nullptr) {
            const sparseSdf::SparseSdfGridUniforms inactiveUniforms{};
            std::memcpy(mapped, &inactiveUniforms, sizeof(inactiveUniforms));
            SDL_UnmapGPUTransferBuffer(device, fallbackUploadTransferBuffer);
            if (SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer); copyPass != nullptr) {
                const SDL_GPUTransferBufferLocation sourceLocation{fallbackUploadTransferBuffer, 0U};
                const SDL_GPUBufferRegion destinationRegion{fallbackSparseSdfGridStateBuffer, 0U,
                                                            static_cast<std::uint32_t>(sizeof(inactiveUniforms))};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
                SDL_EndGPUCopyPass(copyPass);
            } else {
                return false;
            }
        } else {
            return false;
        }
        pendingInitialization = true;
        return true;
    }

    void release(SDL_GPUDevice* device) noexcept {
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackColorTexture2d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture2dArray);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture3d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackIndirectionTexture3d);
        if (device != nullptr) {
            if (fallbackSparseSdfGridStateBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackSparseSdfGridStateBuffer);
            }
            if (fallbackUploadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, fallbackUploadTransferBuffer);
            }
        }
        fallbackSparseSdfGridStateBuffer = nullptr;
        fallbackUploadTransferBuffer = nullptr;
        initialized = pendingInitialization = false;
    }
};

inline void releaseVisibilityBufferResources(SDL_GPUDevice* device, VisibilityBufferResources& resources) noexcept {
    if (device != nullptr) {
        if (resources.visibilityPayloadTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.visibilityPayloadTexture);
        }
        if (resources.visibilityHardwareDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.visibilityHardwareDepthTexture);
        }
        if (resources.visibilityDepthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.visibilityDepthBuffer);
        }
        if (resources.resolvedSurfaceBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.resolvedSurfaceBuffer);
        }
        if (resources.visibilitySurfelWinnerBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.visibilitySurfelWinnerBuffer);
        }
    }
    resources = {};
}

[[nodiscard]] inline bool ensureVisibilityBufferResourcesAllocated(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                                   std::uint32_t heightPixels,
                                                                   VisibilityBufferResources& resources) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(widthPixels, heightPixels)) {
        return true;
    }
    releaseVisibilityBufferResources(device, resources);

    const SDL_GPUTextureCreateInfo payloadTextureInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = visibilityPayloadTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER |
                 SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    const SDL_GPUTextureCreateInfo hardwareDepthTextureInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = visibilityHardwareDepthFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };

    const std::uint32_t pixelCount = widthPixels * heightPixels;
    const SDL_GPUBufferCreateInfo depthBufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                 SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
        .props = 0U,
    };
    const SDL_GPUBufferCreateInfo resolvedSurfaceBufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = pixelCount * resolvedSurfaceSampleByteSize,
        .props = 0U,
    };

    resources.visibilityPayloadTexture = SDL_CreateGPUTexture(device, &payloadTextureInfo);
    resources.visibilityHardwareDepthTexture = SDL_CreateGPUTexture(device, &hardwareDepthTextureInfo);
    resources.visibilityDepthBuffer = SDL_CreateGPUBuffer(device, &depthBufferInfo);
    resources.resolvedSurfaceBuffer = SDL_CreateGPUBuffer(device, &resolvedSurfaceBufferInfo);
    if (resources.visibilityPayloadTexture == nullptr || resources.visibilityHardwareDepthTexture == nullptr ||
        resources.visibilityDepthBuffer == nullptr || resources.resolvedSurfaceBuffer == nullptr) {
        releaseVisibilityBufferResources(device, resources);
        return false;
    }
    resources.widthPixels = widthPixels;
    resources.heightPixels = heightPixels;
    return true;
}

[[nodiscard]] inline bool ensureVisibilitySurfelWinnerBufferAllocated(SDL_GPUDevice* device,
                                                                      VisibilityBufferResources& resources) noexcept {
    if (device == nullptr || resources.widthPixels == 0U || resources.heightPixels == 0U) {
        return false;
    }
    if (resources.visibilitySurfelWinnerBuffer != nullptr) {
        return true;
    }
    const std::uint32_t pixelCount = resources.widthPixels * resources.heightPixels;
    const SDL_GPUBufferCreateInfo winnerBufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        .size = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
        .props = 0U,
    };
    resources.visibilitySurfelWinnerBuffer = SDL_CreateGPUBuffer(device, &winnerBufferInfo);
    return resources.visibilitySurfelWinnerBuffer != nullptr;
}

[[nodiscard]] inline bool ensureVisibilityDrawRecordBufferCapacity(SDL_GPUDevice* device,
                                                                   std::uint32_t requiredRecordCount,
                                                                   SDL_GPUBuffer*& storageBufferInOut,
                                                                   SDL_GPUTransferBuffer*& transferBufferInOut,
                                                                   std::uint32_t& capacityCountInOut) noexcept {
    return device::ensureGrowingUploadStorageBuffer(
        device, SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, static_cast<std::uint32_t>(sizeof(VisibilityDrawRecord)),
        initialVisibilityDrawRecordCapacity, maximumVisibilityDrawRecordCapacity, requiredRecordCount,
        storageBufferInOut, transferBufferInOut, capacityCountInOut);
}

} // namespace derivean::render::visibilityBuffer::detail
