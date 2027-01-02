#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>

namespace derivean::render::epipolarGodRays::detail {

inline void releaseEpipolarGodRaysResources(SDL_GPUDevice* device, EpipolarGodRaysResources& resources) noexcept {
    if (device != nullptr) {
        device::releaseTextureIfValid(device, resources.epipolarDepthTexture);
        device::releaseTextureIfValid(device, resources.epipolarInterpolationSourceTexture);
        device::releaseTextureIfValid(device, resources.epipolarInitialScatteringTexture);
        device::releaseTextureIfValid(device, resources.epipolarInterpolatedScatteringTexture);
        device::releaseTextureIfValid(device, resources.fallbackShadowTexture2d);
        device::releaseTextureIfValid(device, resources.fallbackClipmapTexture2dArray);
        device::releaseTextureIfValid(device, resources.fallbackTransmittanceTexture2d);
        if (resources.epipolarSliceEndpointsBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarSliceEndpointsBuffer);
        }
        if (resources.epipolarRaymarchWorkListBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarRaymarchWorkListBuffer);
        }
        if (resources.epipolarIndirectDispatchAndCountersBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarIndirectDispatchAndCountersBuffer);
        }
        if (resources.fallbackPageTableBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.fallbackPageTableBuffer);
        }
        if (resources.indirectResetTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, resources.indirectResetTransferBuffer);
        }
        for (EpipolarTelemetryReadbackSlot& slot : resources.telemetryRingSlots) {
            if (slot.pendingFence != nullptr) {
                SDL_ReleaseGPUFence(device, slot.pendingFence);
            }
            if (slot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, slot.downloadTransferBuffer);
            }
        }
    }
    resources = {};
}

[[nodiscard]] inline bool createFixedEpipolarGodRaysResources(SDL_GPUDevice* device,
                                                              EpipolarGodRaysResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }
    if (resourcesOut.isComplete()) {
        return true;
    }
    releaseEpipolarGodRaysResources(device, resourcesOut);

    constexpr SDL_GPUTextureUsageFlags sampledStorageUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags integerStorageUsage =
        SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags fallbackTextureUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;

    const SDL_GPUTextureFormat resolvedSourceFormat =
        SDL_GPUTextureSupportsFormat(device, epipolarInterpolationSourceTextureFormat, SDL_GPU_TEXTURETYPE_2D,
                                     integerStorageUsage)
            ? epipolarInterpolationSourceTextureFormat
            : SDL_GPU_TEXTUREFORMAT_R32_UINT;
    const std::size_t sourceBytesPerTexel = (resolvedSourceFormat == SDL_GPU_TEXTUREFORMAT_R16_UINT) ? 2ULL : 4ULL;

    resourcesOut.interpolationSourceFormat = resolvedSourceFormat;
    resourcesOut.epipolarDepthTexture = device::createTexture2d(device, epipolarSampleCount, epipolarSliceCount,
                                                                epipolarDepthTextureFormat, sampledStorageUsage);
    resourcesOut.epipolarInterpolationSourceTexture = device::createTexture2d(
        device, epipolarSampleCount, epipolarSliceCount, resolvedSourceFormat, integerStorageUsage);
    resourcesOut.epipolarInitialScatteringTexture = device::createTexture2d(
        device, epipolarSampleCount, epipolarSliceCount, epipolarScatteringTextureFormat, sampledStorageUsage);
    resourcesOut.epipolarInterpolatedScatteringTexture = device::createTexture2d(
        device, epipolarSampleCount, epipolarSliceCount, epipolarScatteringTextureFormat, sampledStorageUsage);

    resourcesOut.fallbackShadowTexture2d =
        device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackTextureUsage);
    resourcesOut.fallbackClipmapTexture2dArray =
        device::createFallbackTexture2dArray(device, device::fallbackHdrColorTextureFormat);
    resourcesOut.fallbackTransmittanceTexture2d =
        device::createTexture2d(device, 1U, 1U, device::fallbackHdrColorTextureFormat, fallbackTextureUsage);

    constexpr std::uint32_t sliceEndpointsBytes = epipolarSliceCount * 16U;
    constexpr std::uint32_t workListBytes =
        epipolarTotalSampleCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t fallbackPageTableBytes = sizeof(std::uint32_t);
    constexpr SDL_GPUBufferUsageFlags readWriteStorageBufferUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    const SDL_GPUBufferCreateInfo sliceEndpointsInformation{
        .usage = readWriteStorageBufferUsage,
        .size = sliceEndpointsBytes,
        .props = 0U,
    };
    const SDL_GPUBufferCreateInfo workListInformation{
        .usage = readWriteStorageBufferUsage,
        .size = workListBytes,
        .props = 0U,
    };
    const SDL_GPUBufferCreateInfo indirectCountersInformation{
        .usage = readWriteStorageBufferUsage | SDL_GPU_BUFFERUSAGE_INDIRECT,
        .size = epipolarIndirectDispatchAndCountersBytes,
        .props = 0U,
    };
    const SDL_GPUBufferCreateInfo fallbackPageTableInformation{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = fallbackPageTableBytes,
        .props = 0U,
    };
    resourcesOut.epipolarSliceEndpointsBuffer = SDL_CreateGPUBuffer(device, &sliceEndpointsInformation);
    resourcesOut.epipolarRaymarchWorkListBuffer = SDL_CreateGPUBuffer(device, &workListInformation);
    resourcesOut.epipolarIndirectDispatchAndCountersBuffer = SDL_CreateGPUBuffer(device, &indirectCountersInformation);
    resourcesOut.fallbackPageTableBuffer = SDL_CreateGPUBuffer(device, &fallbackPageTableInformation);

    const SDL_GPUTransferBufferCreateInfo resetTransferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = epipolarIndirectDispatchAndCountersBytes,
        .props = 0U,
    };
    resourcesOut.indirectResetTransferBuffer = SDL_CreateGPUTransferBuffer(device, &resetTransferInformation);
    if (resourcesOut.indirectResetTransferBuffer != nullptr) {
        void* mapped = SDL_MapGPUTransferBuffer(device, resourcesOut.indirectResetTransferBuffer, false);
        if (mapped == nullptr) {
            releaseEpipolarGodRaysResources(device, resourcesOut);
            return false;
        }
        // Words [0..3]: counters (0, 0, totalSamples, 0); words [4..6]: indirect dispatch {groupCountX=0, 1, 1}.
        const std::array<std::uint32_t, epipolarCounterWordCount> initialWords{
            0U, 0U, epipolarTotalSampleCount, 0U, 0U, 1U, 1U, 0U};
        std::memcpy(mapped, initialWords.data(), epipolarIndirectDispatchAndCountersBytes);
        SDL_UnmapGPUTransferBuffer(device, resourcesOut.indirectResetTransferBuffer);
    }

    const SDL_GPUTransferBufferCreateInfo downloadTransferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = epipolarIndirectDispatchAndCountersBytes,
        .props = 0U,
    };
    for (EpipolarTelemetryReadbackSlot& slot : resourcesOut.telemetryRingSlots) {
        slot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &downloadTransferInformation);
        if (slot.downloadTransferBuffer == nullptr) {
            releaseEpipolarGodRaysResources(device, resourcesOut);
            return false;
        }
    }

    if (!resourcesOut.isComplete()) {
        releaseEpipolarGodRaysResources(device, resourcesOut);
        return false;
    }

    const std::size_t texelCount =
        static_cast<std::size_t>(epipolarSampleCount) * static_cast<std::size_t>(epipolarSliceCount);
    const std::size_t depthTextureBytes = texelCount * 4ULL;
    const std::size_t sourceTextureBytes = texelCount * sourceBytesPerTexel;
    const std::size_t scatteringTexturesBytes = texelCount * 8ULL * 2ULL;
    resourcesOut.allocatedGpuBytes = depthTextureBytes + sourceTextureBytes + scatteringTexturesBytes +
                                     static_cast<std::size_t>(sliceEndpointsBytes) +
                                     static_cast<std::size_t>(workListBytes) +
                                     static_cast<std::size_t>(epipolarIndirectDispatchAndCountersBytes) +
                                     static_cast<std::size_t>(fallbackPageTableBytes);
    resourcesOut.textureAllocationCount = 1U;
    return true;
}

[[nodiscard]] inline bool initializeFallbackResourcesOnGpu(SDL_GPUCommandBuffer* commandBuffer,
                                                           const EpipolarGodRaysResources& resources) noexcept {
    if (commandBuffer == nullptr || !resources.isComplete()) {
        return false;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackShadowTexture2d, 1.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackTransmittanceTexture2d, 1.0f)) {
        return false;
    }
    const SDL_GPUColorTargetInfo clipmapFallbackTarget{
        .texture = resources.fallbackClipmapTexture2dArray,
        .mip_level = 0U,
        .layer_or_depth_plane = 0U,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* clipmapClearPass = SDL_BeginGPURenderPass(commandBuffer, &clipmapFallbackTarget, 1U, nullptr);
    if (clipmapClearPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(clipmapClearPass);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation zeroSource{resources.indirectResetTransferBuffer, 0U};
    const SDL_GPUBufferRegion pageTableDestination{resources.fallbackPageTableBuffer, 0U, sizeof(std::uint32_t)};
    SDL_UploadToGPUBuffer(copyPass, &zeroSource, &pageTableDestination, false);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::epipolarGodRays::detail
