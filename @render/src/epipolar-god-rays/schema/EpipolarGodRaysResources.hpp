#pragma once

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::epipolarGodRays {

struct EpipolarGodRaysPipelineSet {
    SDL_GPUComputePipeline* buildSlicesPipeline = nullptr;
    SDL_GPUComputePipeline* raymarchScatteringPipeline = nullptr;
    SDL_GPUComputePipeline* interpolateScatteringPipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeSdrPipeline = nullptr;
    SDL_GPUTextureFormat compositeFallbackColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;

    [[nodiscard]] bool isComplete() const noexcept {
        return buildSlicesPipeline != nullptr && raymarchScatteringPipeline != nullptr &&
               interpolateScatteringPipeline != nullptr && compositeHdrPipeline != nullptr &&
               compositeSdrPipeline != nullptr;
    }
};

struct EpipolarTelemetryReadbackSlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* pendingFence = nullptr;
    bool inFlight = false;
};

struct EpipolarGodRaysResources {
    SDL_GPUTexture* epipolarDepthTexture = nullptr;
    SDL_GPUTexture* epipolarInterpolationSourceTexture = nullptr;
    SDL_GPUTexture* epipolarInitialScatteringTexture = nullptr;
    SDL_GPUTexture* epipolarInterpolatedScatteringTexture = nullptr;
    SDL_GPUTexture* fallbackShadowTexture2d = nullptr;
    SDL_GPUTexture* fallbackClipmapTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTransmittanceTexture2d = nullptr;
    SDL_GPUBuffer* epipolarSliceEndpointsBuffer = nullptr;
    SDL_GPUBuffer* epipolarRaymarchWorkListBuffer = nullptr;
    SDL_GPUBuffer* epipolarIndirectDispatchAndCountersBuffer = nullptr;
    SDL_GPUBuffer* fallbackPageTableBuffer = nullptr;
    SDL_GPUBuffer* fallbackVolumetricBeerShadowBuffer = nullptr;
    std::array<EpipolarTelemetryReadbackSlot, epipolarTelemetryRingSlotCount> telemetryRingSlots{};
    SDL_GPUTextureFormat interpolationSourceFormat = epipolarInterpolationSourceTextureFormat;
    std::size_t allocatedGpuBytes = 0U;
    std::uint32_t textureAllocationCount = 0U;
    bool ownsSliceEndpointsBuffer = false;
    bool ownsRaymarchWorkListBuffer = false;

    [[nodiscard]] bool hasFixedResourcesComplete() const noexcept {
        return epipolarDepthTexture != nullptr && epipolarInterpolationSourceTexture != nullptr &&
               epipolarInitialScatteringTexture != nullptr && epipolarInterpolatedScatteringTexture != nullptr &&
               fallbackShadowTexture2d != nullptr && fallbackClipmapTexture2dArray != nullptr &&
               fallbackTransmittanceTexture2d != nullptr && epipolarIndirectDispatchAndCountersBuffer != nullptr &&
               fallbackPageTableBuffer != nullptr && fallbackVolumetricBeerShadowBuffer != nullptr;
    }

    [[nodiscard]] bool isComplete() const noexcept {
        return hasFixedResourcesComplete() && epipolarSliceEndpointsBuffer != nullptr &&
               epipolarRaymarchWorkListBuffer != nullptr;
    }
};

} // namespace derivean::render::epipolarGodRays
