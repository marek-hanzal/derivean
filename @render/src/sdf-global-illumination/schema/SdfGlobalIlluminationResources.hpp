#pragma once

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::sdfGlobalIllumination {

// Half-resolution GPU targets for Band A 1-bounce SDF cone-traced global illumination:
// - 1x half-resolution R16G16B16A16_FLOAT raw cone-traced bounce radiance + sky visibility (7.03 MiB @ 1440p)
// - 2x half-resolution R16G16B16A16_FLOAT ping-pong temporally accumulated + bilaterally filtered history (14.06 MiB)
// - 2x half-resolution R32_UINT ping-pong packed octahedral normal + f16 linear depth guide (7.03 MiB)
// Total @ 2560x1440 = 29,491,200 bytes (28.125 MiB).
struct SdfGlobalIlluminationResources {
    SDL_GPUTexture* rawRadianceAndSkyTexture = nullptr;
    std::array<SDL_GPUTexture*, 2U> historyRadianceTextures{nullptr, nullptr};
    std::array<SDL_GPUTexture*, 2U> guideNormalAndDepthTextures{nullptr, nullptr};

    SDL_GPUTextureFormat radianceFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureFormat guideFormat = SDL_GPU_TEXTUREFORMAT_INVALID;

    std::uint32_t targetWidthPixels = 0U;
    std::uint32_t targetHeightPixels = 0U;
    std::uint32_t halfWidthPixels = 0U;
    std::uint32_t halfHeightPixels = 0U;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t widthPixels, std::uint32_t heightPixels) const noexcept {
        return targetWidthPixels == widthPixels && targetHeightPixels == heightPixels &&
               rawRadianceAndSkyTexture != nullptr && historyRadianceTextures[0U] != nullptr &&
               historyRadianceTextures[1U] != nullptr && guideNormalAndDepthTextures[0U] != nullptr &&
               guideNormalAndDepthTextures[1U] != nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (!isAllocatedFor(targetWidthPixels, targetHeightPixels) || halfWidthPixels == 0U || halfHeightPixels == 0U) {
            return 0U;
        }
        const std::size_t halfPixelCount =
            static_cast<std::size_t>(halfWidthPixels) * static_cast<std::size_t>(halfHeightPixels);
        constexpr std::size_t radianceBytesPerPixel = 8U;
        constexpr std::size_t guideBytesPerPixel = 4U;
        return 3U * halfPixelCount * radianceBytesPerPixel + 2U * halfPixelCount * guideBytesPerPixel;
    }
};

} // namespace derivean::render::sdfGlobalIllumination
