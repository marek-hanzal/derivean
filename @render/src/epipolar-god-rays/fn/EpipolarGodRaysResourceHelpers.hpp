#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysResources.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"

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
        if (resources.ownsSliceEndpointsBuffer && resources.epipolarSliceEndpointsBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarSliceEndpointsBuffer);
        }
        if (resources.ownsRaymarchWorkListBuffer && resources.epipolarRaymarchWorkListBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarRaymarchWorkListBuffer);
        }
        if (resources.epipolarIndirectDispatchAndCountersBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.epipolarIndirectDispatchAndCountersBuffer);
        }
        if (resources.fallbackPageTableBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.fallbackPageTableBuffer);
        }
        if (resources.fallbackVolumetricBeerShadowBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.fallbackVolumetricBeerShadowBuffer);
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

[[nodiscard]] inline std::size_t computeEpipolarOwnedGpuBytes(const EpipolarGodRaysResources& resources) noexcept {
    if (!resources.hasFixedResourcesComplete()) {
        return 0ULL;
    }
    const std::size_t sourceBytesPerTexel =
        (resources.interpolationSourceFormat == SDL_GPU_TEXTUREFORMAT_R16_UINT) ? 2ULL : 4ULL;
    const std::size_t texelCount =
        static_cast<std::size_t>(epipolarSampleCount) * static_cast<std::size_t>(epipolarSliceCount);
    const std::size_t depthTextureBytes = texelCount * 4ULL;
    const std::size_t sourceTextureBytes = texelCount * sourceBytesPerTexel;
    const std::size_t scatteringTexturesBytes = texelCount * 8ULL * 2ULL;
    constexpr std::size_t sliceEndpointsBytes = static_cast<std::size_t>(epipolarSliceCount) * 16ULL;
    constexpr std::size_t workListBytes = static_cast<std::size_t>(epipolarTotalSampleCount) * sizeof(std::uint32_t);
    constexpr std::size_t fallbackPageTableBytes = sizeof(std::uint32_t);
    return depthTextureBytes + sourceTextureBytes + scatteringTexturesBytes +
           (resources.ownsSliceEndpointsBuffer ? sliceEndpointsBytes : 0ULL) +
           (resources.ownsRaymarchWorkListBuffer ? workListBytes : 0ULL) +
           static_cast<std::size_t>(epipolarIndirectDispatchAndCountersBytes) + fallbackPageTableBytes;
}

[[nodiscard]] inline bool ensureEpipolarTransientWorkBuffers(
    SDL_GPUDevice* device, EpipolarGodRaysResources& resourcesInOut,
    SDL_GPUBuffer* externalSliceEndpointsBuffer = nullptr,
    SDL_GPUBuffer* externalRaymarchWorkListBuffer = nullptr) noexcept {
    if (device == nullptr || !resourcesInOut.hasFixedResourcesComplete()) {
        return false;
    }
    constexpr std::uint32_t sliceEndpointsBytes = epipolarSliceCount * 16U;
    constexpr std::uint32_t workListBytes =
        epipolarTotalSampleCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr SDL_GPUBufferUsageFlags readWriteStorageBufferUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    if (externalSliceEndpointsBuffer != nullptr) {
        if (resourcesInOut.ownsSliceEndpointsBuffer && resourcesInOut.epipolarSliceEndpointsBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resourcesInOut.epipolarSliceEndpointsBuffer);
        }
        resourcesInOut.epipolarSliceEndpointsBuffer = externalSliceEndpointsBuffer;
        resourcesInOut.ownsSliceEndpointsBuffer = false;
    } else if (!resourcesInOut.ownsSliceEndpointsBuffer || resourcesInOut.epipolarSliceEndpointsBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo sliceEndpointsInformation{
            .usage = readWriteStorageBufferUsage,
            .size = sliceEndpointsBytes,
            .props = 0U,
        };
        resourcesInOut.epipolarSliceEndpointsBuffer = SDL_CreateGPUBuffer(device, &sliceEndpointsInformation);
        resourcesInOut.ownsSliceEndpointsBuffer = resourcesInOut.epipolarSliceEndpointsBuffer != nullptr;
    }

    if (externalRaymarchWorkListBuffer != nullptr) {
        if (resourcesInOut.ownsRaymarchWorkListBuffer && resourcesInOut.epipolarRaymarchWorkListBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resourcesInOut.epipolarRaymarchWorkListBuffer);
        }
        resourcesInOut.epipolarRaymarchWorkListBuffer = externalRaymarchWorkListBuffer;
        resourcesInOut.ownsRaymarchWorkListBuffer = false;
    } else if (!resourcesInOut.ownsRaymarchWorkListBuffer || resourcesInOut.epipolarRaymarchWorkListBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo workListInformation{
            .usage = readWriteStorageBufferUsage,
            .size = workListBytes,
            .props = 0U,
        };
        resourcesInOut.epipolarRaymarchWorkListBuffer = SDL_CreateGPUBuffer(device, &workListInformation);
        resourcesInOut.ownsRaymarchWorkListBuffer = resourcesInOut.epipolarRaymarchWorkListBuffer != nullptr;
    }

    if (!resourcesInOut.isComplete()) {
        return false;
    }
    resourcesInOut.allocatedGpuBytes = computeEpipolarOwnedGpuBytes(resourcesInOut);
    return true;
}

[[nodiscard]] inline bool createFixedEpipolarGodRaysResources(SDL_GPUDevice* device,
                                                              EpipolarGodRaysResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }
    if (resourcesOut.hasFixedResourcesComplete()) {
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

    constexpr std::uint32_t fallbackPageTableBytes = sizeof(std::uint32_t);
    constexpr SDL_GPUBufferUsageFlags readWriteStorageBufferUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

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
    const SDL_GPUBufferCreateInfo fallbackBeerShadowInformation{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = volumetricShadows::volumetricBeerShadowFallbackBufferByteSize,
        .props = 0U,
    };
    resourcesOut.epipolarIndirectDispatchAndCountersBuffer = SDL_CreateGPUBuffer(device, &indirectCountersInformation);
    resourcesOut.fallbackPageTableBuffer = SDL_CreateGPUBuffer(device, &fallbackPageTableInformation);
    resourcesOut.fallbackVolumetricBeerShadowBuffer = SDL_CreateGPUBuffer(device, &fallbackBeerShadowInformation);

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

    if (!resourcesOut.hasFixedResourcesComplete()) {
        releaseEpipolarGodRaysResources(device, resourcesOut);
        return false;
    }

    resourcesOut.allocatedGpuBytes = computeEpipolarOwnedGpuBytes(resourcesOut);
    resourcesOut.textureAllocationCount = 1U;
    return true;
}

[[nodiscard]] inline bool initializeFallbackResourcesOnGpu(unifiedMemory::UnifiedMemoryUploadRing* uploadRing,
                                                           SDL_GPUCommandBuffer* commandBuffer,
                                                           const EpipolarGodRaysResources& resources) noexcept {
    if (uploadRing == nullptr || commandBuffer == nullptr || !resources.hasFixedResourcesComplete()) {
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

    constexpr std::uint32_t zeroPageEntry = 0U;
    if (!uploadRing->uploadBuffer(commandBuffer, resources.fallbackPageTableBuffer, 0U, &zeroPageEntry,
                                  sizeof(zeroPageEntry), false)) {
        return false;
    }
    constexpr std::array<std::uint8_t, volumetricShadows::volumetricBeerShadowFallbackBufferByteSize> zeroBeerHeader{};
    return uploadRing->uploadBuffer(commandBuffer, resources.fallbackVolumetricBeerShadowBuffer, 0U,
                                    zeroBeerHeader.data(),
                                    volumetricShadows::volumetricBeerShadowFallbackBufferByteSize, false);
}

} // namespace derivean::render::epipolarGodRays::detail
