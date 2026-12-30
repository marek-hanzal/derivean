#pragma once

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// RAII owner for half-resolution Jimenez et al. (2016) compute screen-space horizon-based ambient occlusion
// and its depth-aware cross-bilateral filter pass, plus a 1x1 white fallback texture when inactive.
class ScreenSpaceAmbientOcclusion {
  public:
    ScreenSpaceAmbientOcclusion() = default;
    ~ScreenSpaceAmbientOcclusion();
    ScreenSpaceAmbientOcclusion(const ScreenSpaceAmbientOcclusion&) = delete;
    ScreenSpaceAmbientOcclusion& operator=(const ScreenSpaceAmbientOcclusion&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool computeOcclusion(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget,
                                        std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
                                        const std::optional<SDL_Rect>& viewport, float verticalFieldOfViewRadians,
                                        float aspectRatio, float nearPlaneMeters, float farPlaneMeters) noexcept;

    [[nodiscard]] bool computeOcclusionFromVisibilityDepth(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, std::uint32_t depthWidthPixels,
        std::uint32_t depthHeightPixels, const std::optional<SDL_Rect>& viewport, float verticalFieldOfViewRadians,
        float aspectRatio, float nearPlaneMeters, float farPlaneMeters) noexcept;

    void setInactive() noexcept;
    void bind(SDL_GPURenderPass* renderPass, std::uint32_t slotIndex = 13U) const noexcept;

    // Returns (inverseDoubleHalfWidth, inverseDoubleHalfHeight, activeFlag, 0.0) for Pass-1 shader sampling.
    [[nodiscard]] glm::vec4 samplingCoordinateScaleAndActive() const noexcept;

    [[nodiscard]] double lastEncodeMilliseconds() const noexcept {
        return lastEncodeMilliseconds_;
    }

    [[nodiscard]] bool isActiveThisFrame() const noexcept {
        return activeThisFrame_;
    }

    [[nodiscard]] SDL_GPUTexture* filteredOcclusionTexture() const noexcept {
        return filteredOcclusionTexture_;
    }

    [[nodiscard]] SDL_GPUTextureFormat filteredFormat() const noexcept {
        return filteredFormat_;
    }

    [[nodiscard]] std::uint32_t halfWidthPixels() const noexcept {
        return halfWidthPixels_;
    }

    [[nodiscard]] std::uint32_t halfHeightPixels() const noexcept {
        return halfHeightPixels_;
    }

  private:
    void releaseHalfResolutionTextures() noexcept;
    [[nodiscard]] bool ensureHalfResolutionTextures(std::uint32_t halfWidthPixels,
                                                    std::uint32_t halfHeightPixels) noexcept;
    [[nodiscard]] bool computeOcclusionInternal(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget,
                                                SDL_GPUBuffer* visibilityDepthBuffer, std::uint32_t depthWidthPixels,
                                                std::uint32_t depthHeightPixels,
                                                const std::optional<SDL_Rect>& viewport,
                                                float verticalFieldOfViewRadians, float aspectRatio,
                                                float nearPlaneMeters, float farPlaneMeters) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* computeOcclusionPipeline_ = nullptr;
    SDL_GPUComputePipeline* computeVisibilityOcclusionPipeline_ = nullptr;
    SDL_GPUComputePipeline* filterOcclusionPipeline_ = nullptr;
    SDL_GPUTexture* rawOcclusionAndDepthTexture_ = nullptr;
    SDL_GPUTexture* filteredOcclusionTexture_ = nullptr;
    SDL_GPUTexture* fallbackWhiteTexture_ = nullptr;
    SDL_GPUTextureFormat filteredFormat_ = SDL_GPU_TEXTUREFORMAT_R8_UNORM;
    std::uint32_t halfWidthPixels_ = 0U;
    std::uint32_t halfHeightPixels_ = 0U;
    bool activeThisFrame_ = false;
    double lastEncodeMilliseconds_ = 0.0;
};

} // namespace world
} // namespace derivean::render
