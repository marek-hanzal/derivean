#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::horizonPanorama {

struct HorizonPanoramaPipelineSet {
    SDL_GPUComputePipeline* sweepGeometryPipeline = nullptr;
    SDL_GPUComputePipeline* shadeSlicePipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeSdrPipeline = nullptr;
    SDL_GPUTextureFormat compositeFallbackColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;

    [[nodiscard]] bool isComplete() const noexcept {
        return sweepGeometryPipeline != nullptr && shadeSlicePipeline != nullptr && compositeHdrPipeline != nullptr &&
               compositeSdrPipeline != nullptr;
    }
};

struct HorizonPanoramaAsyncReadbackSlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* completionFence = nullptr;
};

struct HorizonPanoramaResources {
    SDL_GPUTexture* radianceAndCoverageTexture = nullptr;
    SDL_GPUTexture* radialDistanceTexture = nullptr;
    SDL_GPUTexture* fallbackTransmittanceTexture = nullptr;
    SDL_GPUTexture* fallbackCloudNoiseTexture = nullptr;
    SDL_GPUBuffer* columnActivePixelCountsBuffer = nullptr;
    SDL_GPUBuffer* fallbackVisibilityDepthBuffer = nullptr;
    SDL_GPUSampler* panoramaLinearRepeatClampSampler = nullptr;
    SDL_GPUSampler* panoramaNearestRepeatClampSampler = nullptr;
    std::array<HorizonPanoramaAsyncReadbackSlot, horizonPanoramaAsyncReadbackSlotCount> readbackSlots{};
    std::size_t allocatedGpuBytes = 0U;

    [[nodiscard]] bool isComplete() const noexcept {
        return radianceAndCoverageTexture != nullptr && radialDistanceTexture != nullptr &&
               fallbackTransmittanceTexture != nullptr && fallbackCloudNoiseTexture != nullptr &&
               columnActivePixelCountsBuffer != nullptr && fallbackVisibilityDepthBuffer != nullptr &&
               panoramaLinearRepeatClampSampler != nullptr && panoramaNearestRepeatClampSampler != nullptr;
    }
};

} // namespace derivean::render::horizonPanorama
