#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class SpaceSkyTextures;
class VolumetricCloudNoiseTextures;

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
                                              bool hasOpaquePlanetSurface = false);

    void drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const PlanetSurfaceSkyUniforms& skyUniforms, const SpaceSkyTextures& skyTextures,
                       bool useLinearHdrPipeline) const noexcept;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t targetBytes = static_cast<std::size_t>(layerWidthPixels_) *
                                        static_cast<std::size_t>(layerHeightPixels_) *
                                        filmicPostProcess::hdrSceneTextureBytesPerTexel;
        return (inscatterTexture_ != nullptr ? targetBytes : 0U) +
               (transmittanceTexture_ != nullptr ? targetBytes : 0U);
    }

  private:
    void releaseAtmosphereTextures() noexcept;
    [[nodiscard]] bool ensureAtmosphereTextures(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* atmosphereLayerPipeline_ = nullptr;
    SDL_GPUTexture* inscatterTexture_ = nullptr;
    SDL_GPUTexture* transmittanceTexture_ = nullptr;
    std::uint32_t layerWidthPixels_ = 0U;
    std::uint32_t layerHeightPixels_ = 0U;
};

} // namespace world
} // namespace derivean::render
