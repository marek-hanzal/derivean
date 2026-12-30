#pragma once

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::temporalAntialiasing {

[[nodiscard]] constexpr std::size_t temporalTextureBytesPerPixel(SDL_GPUTextureFormat textureFormat) noexcept {
    switch (textureFormat) {
    case SDL_GPU_TEXTUREFORMAT_R8_UNORM:
        return 1U;
    case SDL_GPU_TEXTUREFORMAT_R16_FLOAT:
        return 2U;
    case SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT:
    case SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R32_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM:
        return 4U;
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT:
        return 8U;
    default:
        return 4U;
    }
}

// GPU resources owned by TemporalAntialiasingRenderer:
// - 2x full-resolution R11G11B10_UFLOAT ping-pong linear HDR history textures (28.125 MiB @ 1440p)
// - 1x half-resolution R16G16_FLOAT UV-space motion vector texture (3.516 MiB @ 1440p, reusable by #621 SDF GI)
// - 1x half-resolution R8_UNORM disocclusion confidence texture (0.879 MiB @ 1440p, reusable by #621 SDF GI)
// - 2x half-resolution R16_FLOAT ping-pong linear depth textures (3.516 MiB @ 1440p)
// Total @ 2560x1440 = 37,785,600 bytes (36.04 MiB / 37.79 MB <= 40 MB budget!).
struct TemporalAntialiasingResources {
    std::array<SDL_GPUTexture*, 2U> historyColorTextures{nullptr, nullptr};
    SDL_GPUTexture* motionVectorTexture = nullptr;
    SDL_GPUTexture* disocclusionConfidenceTexture = nullptr;
    std::array<SDL_GPUTexture*, 2U> halfResolutionLinearDepthTextures{nullptr, nullptr};

    SDL_GPUTextureFormat historyColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureFormat motionVectorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureFormat disocclusionConfidenceFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureFormat halfResolutionLinearDepthFormat = SDL_GPU_TEXTUREFORMAT_INVALID;

    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t halfWidthPixels = 0U;
    std::uint32_t halfHeightPixels = 0U;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t targetWidthPixels,
                                      std::uint32_t targetHeightPixels) const noexcept {
        return widthPixels == targetWidthPixels && heightPixels == targetHeightPixels &&
               historyColorTextures[0U] != nullptr && historyColorTextures[1U] != nullptr &&
               motionVectorTexture != nullptr && disocclusionConfidenceTexture != nullptr &&
               halfResolutionLinearDepthTextures[0U] != nullptr && halfResolutionLinearDepthTextures[1U] != nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (!isAllocatedFor(widthPixels, heightPixels) || widthPixels == 0U || heightPixels == 0U) {
            return 0U;
        }
        const std::size_t fullPixelCount =
            static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
        const std::size_t halfPixelCount =
            static_cast<std::size_t>(halfWidthPixels) * static_cast<std::size_t>(halfHeightPixels);
        return 2U * fullPixelCount * temporalTextureBytesPerPixel(historyColorFormat) +
               halfPixelCount * temporalTextureBytesPerPixel(motionVectorFormat) +
               halfPixelCount * temporalTextureBytesPerPixel(disocclusionConfidenceFormat) +
               2U * halfPixelCount * temporalTextureBytesPerPixel(halfResolutionLinearDepthFormat);
    }
};

} // namespace derivean::render::temporalAntialiasing
