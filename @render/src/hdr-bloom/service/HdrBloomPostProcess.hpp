#pragma once

#include "hdr-bloom/constant/HdrBloomSettings.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// RAII owner for the linear RGBA16F HDR scene target and 5-mip Jimenez (2014) GPU-compute optical bloom pyramid
// (shared-memory 13-tap Karis downsample + 9-tap tent in-place compute upsample + pre-AgX composite).
class HdrBloomPostProcess final {
  public:
    HdrBloomPostProcess() = default;
    ~HdrBloomPostProcess();

    HdrBloomPostProcess(const HdrBloomPostProcess&) = delete;
    HdrBloomPostProcess& operator=(const HdrBloomPostProcess&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] SDL_GPUTexture* prepareSceneTarget(std::uint32_t widthPixels, std::uint32_t heightPixels);

    [[nodiscard]] bool applyBloomAndResolve(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* destinationTarget,
                                            SDL_GPUTextureFormat destinationFormat,
                                            const std::optional<SDL_Rect>& viewport = std::nullopt,
                                            float bloomIntensity = hdrBloomIntensity, float exposureScale = 1.0f,
                                            SDL_GPUTexture* sceneSourceOverride = nullptr,
                                            float contrastAdaptiveSharpeningStrength = 0.0f);

    [[nodiscard]] bool isInitialized() const noexcept {
        return graphicsDevice_ != nullptr && device_ != nullptr && downsamplePipeline_ != nullptr &&
               upsamplePipeline_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* hdrSceneTexture() const noexcept {
        return hdrSceneTexture_;
    }

    [[nodiscard]] std::uint32_t hdrSceneWidthPixels() const noexcept {
        return sceneWidthPixels_;
    }

    [[nodiscard]] std::uint32_t hdrSceneHeightPixels() const noexcept {
        return sceneHeightPixels_;
    }

    [[nodiscard]] SDL_GPUTextureFormat hdrSceneFormat() const noexcept {
        return hdrSceneTextureFormat;
    }

    [[nodiscard]] SDL_GPUTexture* bloomMipTexture(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].texture : nullptr;
    }

    [[nodiscard]] std::uint32_t bloomMipWidthPixels(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].widthPixels : 0U;
    }

    [[nodiscard]] std::uint32_t bloomMipHeightPixels(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].heightPixels : 0U;
    }

    [[nodiscard]] SDL_GPUTextureFormat bloomMipFormat() const noexcept {
        return bloomMipFormat_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        std::size_t totalBytes = 0U;
        if (hdrSceneTexture_ != nullptr) {
            totalBytes += static_cast<std::size_t>(sceneWidthPixels_) * static_cast<std::size_t>(sceneHeightPixels_) *
                          hdrSceneTextureBytesPerTexel;
        }
        const std::size_t mipBytesPerTexel = bloomMipFormat_ == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT ? 8ULL : 4ULL;
        for (const BloomMipTarget& mipTarget : bloomMips_) {
            if (mipTarget.texture != nullptr) {
                totalBytes += static_cast<std::size_t>(mipTarget.widthPixels) *
                              static_cast<std::size_t>(mipTarget.heightPixels) * mipBytesPerTexel;
            }
        }
        return totalBytes;
    }

  private:
    struct BloomMipTarget {
        SDL_GPUTexture* texture = nullptr;
        std::uint32_t widthPixels = 0U;
        std::uint32_t heightPixels = 0U;
    };

    void releaseRenderTargets() noexcept;
    [[nodiscard]] SDL_GPUGraphicsPipeline* acquireCompositePipeline(SDL_GPUTextureFormat destinationFormat);

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUComputePipeline* downsamplePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* upsamplePipeline_ = nullptr;
    SDL_GPUTextureFormat bloomMipFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUGraphicsPipeline* cachedCompositePipeline_ = nullptr;
    SDL_GPUTextureFormat cachedCompositeFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTexture* hdrSceneTexture_ = nullptr;
    std::uint32_t sceneWidthPixels_ = 0U;
    std::uint32_t sceneHeightPixels_ = 0U;
    std::array<BloomMipTarget, hdrBloomMipCount> bloomMips_{};
};

} // namespace world
} // namespace derivean::render
