#pragma once

#include "coronal-density-texture/constant/PredictiveScienceCoronaVolume.hpp"
#include "coronal-density-texture/fn/LoadEmbeddedCoronalDensityTexture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "resource/fn/EmbeddedResources.hpp"

#include <array>
#include <cstdio>
#include <cstring>
#include <memory>

namespace derivean::application::test {

inline bool verifyCoronalDensityTextureUpload(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    const auto asset = render::findEmbeddedRenderResource(coronalDensityResourcePath);
    auto* const device = graphicsDevice.deviceHandle();
    const auto releaseTexture = [device](SDL_GPUTexture* texture) {
        SDL_ReleaseGPUTexture(device, texture);
    };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> texture(loadEmbeddedCoronalDensityTexture(device),
                                                                            releaseTexture);
    constexpr std::uint32_t bytesPerTexel = 2;
    constexpr std::uint32_t rowBytes = coronalDensityRadiusSampleCount * bytesPerTexel;
    constexpr std::uint32_t readbackRowStride = 512;
    // Cross both row and layer boundaries, including the last row of the longitude seam.
    constexpr std::array colatitudeRows{0U, 1U, 53U, coronalDensityColatitudeSampleCount - 1U};
    constexpr std::array longitudeLayers{0U, 1U, 127U, coronalDensityLongitudeSampleCount - 1U};
    constexpr std::uint32_t byteCount = readbackRowStride * longitudeLayers.size();
    const SDL_GPUTransferBufferCreateInfo transferInformation{.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                              .size = byteCount};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer);
    if (!texture || !transfer) {
        return false;
    }

    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return false;
    }
    auto* pass = SDL_BeginGPUCopyPass(commands);
    if (!pass) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    for (std::uint32_t sampleIndex = 0; sampleIndex < longitudeLayers.size(); ++sampleIndex) {
        const SDL_GPUTextureRegion source{.texture = texture.get(),
                                          .y = colatitudeRows[sampleIndex],
                                          .z = longitudeLayers[sampleIndex],
                                          .w = coronalDensityRadiusSampleCount,
                                          .h = 1U,
                                          .d = 1U};
        const SDL_GPUTextureTransferInfo target{.transfer_buffer = transfer.get(),
                                                .offset = sampleIndex * readbackRowStride,
                                                .pixels_per_row = readbackRowStride / bytesPerTexel,
                                                .rows_per_layer = 1U};
        SDL_DownloadFromGPUTexture(pass, &source, &target);
    }
    SDL_EndGPUCopyPass(pass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (!fence) {
        return false;
    }
    const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!finished) {
        return false;
    }
    const auto* mapped = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
    if (!mapped) {
        return false;
    }

    bool passed = true;
    for (std::uint32_t sampleIndex = 0; sampleIndex < longitudeLayers.size(); ++sampleIndex) {
        const std::uint32_t sourceRow =
            longitudeLayers[sampleIndex] * coronalDensityColatitudeSampleCount + colatitudeRows[sampleIndex];
        passed &= std::memcmp(mapped + sampleIndex * readbackRowStride, asset.dataPointer + sourceRow * rowBytes,
                              rowBytes) == 0;
    }
    SDL_UnmapGPUTransferBuffer(device, transfer.get());
    std::printf("[solar-corona-psi-upload] Radius rows match the embedded texture across four longitude layers (%s)\n",
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
