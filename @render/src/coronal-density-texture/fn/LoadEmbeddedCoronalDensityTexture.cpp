#include "coronal-density-texture/fn/LoadEmbeddedCoronalDensityTexture.hpp"

#include "coronal-density-texture/constant/PredictiveScienceCoronaVolume.hpp"
#include "resource/fn/EmbeddedResources.hpp"

#include <bit>
#include <cstring>
#include <memory>

namespace derivean::render::world {

SDL_GPUTexture* loadEmbeddedCoronalDensityTexture(SDL_GPUDevice* graphicsDevice) {
    static_assert(std::endian::native == std::endian::little);
    constexpr std::uint32_t bytesPerTexel = 2;
    constexpr std::uint32_t rowBytes = coronalDensityRadiusSampleCount * bytesPerTexel;
    constexpr std::uint32_t byteCount =
        rowBytes * coronalDensityColatitudeSampleCount * coronalDensityLongitudeSampleCount;
    const auto asset = findEmbeddedRenderResource(coronalDensityResourcePath);
    if (asset.isEmpty() || asset.byteCount != byteCount) {
        SDL_SetError("Invalid embedded coronal density volume size");
        return nullptr;
    }

    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R16_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = coronalDensityRadiusSampleCount,
        .height = coronalDensityColatitudeSampleCount,
        .layer_count_or_depth = coronalDensityLongitudeSampleCount,
        .num_levels = 1,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [graphicsDevice](SDL_GPUTexture* texture) {
        SDL_ReleaseGPUTexture(graphicsDevice, texture);
    };
    const auto releaseTransfer = [graphicsDevice](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, transfer);
    };
    std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> texture(
        SDL_CreateGPUTexture(graphicsDevice, &textureInformation), releaseTexture);
    if (!texture) {
        return nullptr;
    }
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteCount,
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> transfer(
        SDL_CreateGPUTransferBuffer(graphicsDevice, &transferInformation), releaseTransfer);
    if (!transfer) {
        return nullptr;
    }
    auto* mapped = static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice, transfer.get(), false));
    if (!mapped) {
        return nullptr;
    }
    std::memcpy(mapped, asset.dataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(graphicsDevice, transfer.get());

    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice);
    if (!commands) {
        return nullptr;
    }
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (!copyPass) {
        SDL_CancelGPUCommandBuffer(commands);
        return nullptr;
    }
    // SDL 3.4.22 Metal uploads use the texture's packed width and slice height.
    // D3D12 SDL realigns the packed source for hardware that requires padding.
    const SDL_GPUTextureTransferInfo source{.transfer_buffer = transfer.get()};
    const SDL_GPUTextureRegion destination{
        .texture = texture.get(),
        .w = coronalDensityRadiusSampleCount,
        .h = coronalDensityColatitudeSampleCount,
        .d = coronalDensityLongitudeSampleCount,
    };
    SDL_UploadToGPUTexture(copyPass, &source, &destination, false);
    SDL_EndGPUCopyPass(copyPass);
    if (!SDL_SubmitGPUCommandBuffer(commands)) {
        return nullptr;
    }
    return texture.release();
}

} // namespace derivean::render::world
