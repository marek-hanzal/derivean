#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class SpaceSkyTextures;
class VolumetricCloudNoiseTextures;

// Resolves the exact half-resolution (capped at 540p) sky atmosphere offscreen target dimensions for a viewport.
[[nodiscard]] constexpr std::pair<std::uint32_t, std::uint32_t> resolveSkyAtmosphereLayerDimensions(
    std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels) noexcept {
    constexpr std::uint32_t minimumHalfResolutionDimensionPixels = 256U;
    constexpr std::uint32_t maximumSkyAtmosphereLayerHeightPixels = 540U;
    std::uint32_t targetWidth = viewportWidthPixels;
    std::uint32_t targetHeight = viewportHeightPixels;
    if (targetWidth >= minimumHalfResolutionDimensionPixels && targetHeight >= minimumHalfResolutionDimensionPixels) {
        targetWidth = std::max(1U, (targetWidth + 1U) / 2U);
        targetHeight = std::max(1U, (targetHeight + 1U) / 2U);
        if (targetHeight > maximumSkyAtmosphereLayerHeightPixels) {
            targetWidth = std::max(
                1U, static_cast<std::uint32_t>((static_cast<std::uint64_t>(targetWidth) *
                                                    static_cast<std::uint64_t>(maximumSkyAtmosphereLayerHeightPixels) +
                                                targetHeight / 2U) /
                                               targetHeight));
            targetHeight = maximumSkyAtmosphereLayerHeightPixels;
        }
    }
    return {targetWidth, targetHeight};
}

// Owns planet-surface sky graphics pipelines and lazily allocated half-resolution RGBA16F offscreen targets
// for the atmospheric shell + 3D volumetric cloud pass (zero offscreen GPU memory allocated on vacuum worlds).
class PlanetSurfaceSkyRenderer final {
  public:
    PlanetSurfaceSkyRenderer() = default;
    ~PlanetSurfaceSkyRenderer();
    PlanetSurfaceSkyRenderer(const PlanetSurfaceSkyRenderer&) = delete;
    PlanetSurfaceSkyRenderer& operator=(const PlanetSurfaceSkyRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAtmosphereLayer(SDL_GPUCommandBuffer* commandBuffer,
                                              const PlanetSurfaceSkyUniforms& skyUniforms,
                                              const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                              std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                              bool hasOpaquePlanetSurface = false,
                                              SDL_GPUTexture* externalInscatterTexture = nullptr);

    void drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const PlanetSurfaceSkyUniforms& skyUniforms, const SpaceSkyTextures& skyTextures,
                       bool useLinearHdrPipeline,
                       SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID,
                       SDL_GPUTexture* auroraAirglowTexture = nullptr) const noexcept;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t targetBytes = static_cast<std::size_t>(layerWidthPixels_) *
                                        static_cast<std::size_t>(layerHeightPixels_) *
                                        filmicPostProcess::hdrSceneTextureBytesPerTexel;
        return ((ownsInscatterTexture_ && inscatterTexture_ != nullptr) ? targetBytes : 0U) +
               (transmittanceTexture_ != nullptr ? targetBytes : 0U);
    }

  private:
    void releaseAtmosphereTextures() noexcept;
    [[nodiscard]] bool ensureAtmosphereTextures(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                SDL_GPUTexture* externalInscatterTexture = nullptr) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* atmosphereLayerPipeline_ = nullptr;
    SDL_GPUTexture* inscatterTexture_ = nullptr;
    SDL_GPUTexture* transmittanceTexture_ = nullptr;
    SDL_GPUTexture* fallbackBlackAuroraTexture_ = nullptr;
    bool fallbackBlackAuroraCleared_ = false;
    bool ownsInscatterTexture_ = false;
    std::uint32_t layerWidthPixels_ = 0U;
    std::uint32_t layerHeightPixels_ = 0U;
};

} // namespace world
} // namespace derivean::render
