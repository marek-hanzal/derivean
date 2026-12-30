#include "space-sky/fn/BakeComputedMilkyWayTexture.hpp"

#include "device/service/GraphicsDevice.hpp"

#include <cstdint>
#include <memory>

namespace derivean::render::world {

SDL_GPUTexture* bakeComputedMilkyWayTexture(const device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t milkyWayTextureWidthTexels = 2048U;
    constexpr std::uint32_t milkyWayTextureHeightTexels = 1024U;
    constexpr std::uint32_t milkyWayThreadGroupSize = 8U;

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    if (gpuDevice == nullptr) {
        SDL_SetError("Baking the computed Milky Way texture requires a graphics device");
        return nullptr;
    }

    SDL_GPUComputePipeline* computePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/space-sky/BakeComputedMilkyWay.comp",
        .readWriteStorageTextureCount = 1U,
        .threadCountX = milkyWayThreadGroupSize,
        .threadCountY = milkyWayThreadGroupSize,
        .threadCountZ = 1U,
    });
    if (computePipeline == nullptr) {
        return nullptr;
    }

    // 2048x1024 RGBA8_UNORM with gamma-2 radiance encoding (range [0, 2.0]) + exact linear dust transmittance in alpha:
    // halves Milky Way VRAM from 16.00 MiB to 8.00 MiB while preserving 14-bit-equivalent scotopic dark precision.
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = milkyWayTextureWidthTexels,
        .height = milkyWayTextureHeightTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [gpuDevice](SDL_GPUTexture* textureHandle) noexcept {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
    };
    std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> bakedTexture(
        SDL_CreateGPUTexture(gpuDevice, &textureInformation), releaseTexture);
    if (!bakedTexture) {
        return nullptr;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return nullptr;
    }

    const SDL_GPUStorageTextureReadWriteBinding outputBinding{
        .texture = bakedTexture.get(),
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return nullptr;
    }

    SDL_BindGPUComputePipeline(computePass, computePipeline);
    SDL_DispatchGPUCompute(computePass, milkyWayTextureWidthTexels / milkyWayThreadGroupSize,
                           milkyWayTextureHeightTexels / milkyWayThreadGroupSize, 1U);
    SDL_EndGPUComputePass(computePass);

    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        return nullptr;
    }
    return bakedTexture.release();
}

} // namespace derivean::render::world
