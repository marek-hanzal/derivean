#pragma once

#include "planet-surface/schema/WaterSurfaceDrawBatch.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <optional>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class OceanWaveFieldTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;

// Dedicated Pass 2 translucent physical 3D refracting water surface GPU service.
// Lazily allocates opaque scene color & reversed-Z depth copy textures strictly when waterChunkCount > 0
// (zero GPU memory allocated on dry, airless, or magma-ocean worlds).
class PlanetWaterSurfaceRenderer final {
  public:
    PlanetWaterSurfaceRenderer() = default;
    ~PlanetWaterSurfaceRenderer();
    PlanetWaterSurfaceRenderer(const PlanetWaterSurfaceRenderer&) = delete;
    PlanetWaterSurfaceRenderer& operator=(const PlanetWaterSurfaceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool drawPass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                SDL_GPUTextureFormat colorFormat, SDL_GPUTexture* depthTarget,
                                std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                const SurfaceLightingClipmap& surfaceClipmap,
                                const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                const OceanWaveFieldTextures& oceanWaveFieldTextures,
                                const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters,
                                float farPlaneMeters, bool useLinearHdrPipeline,
                                const std::optional<SDL_Rect>& viewport,
                                std::span<const WaterSurfaceDrawBatch> batches);

    [[nodiscard]] bool hasOpaqueSceneCopies() const noexcept {
        return opaqueSceneCopyTexture_ != nullptr && opaqueDepthCopyTexture_ != nullptr;
    }

    [[nodiscard]] std::uint32_t copyWidthPixels() const noexcept {
        return copyWidthPixels_;
    }

    [[nodiscard]] std::uint32_t copyHeightPixels() const noexcept {
        return copyHeightPixels_;
    }

  private:
    void releaseOpaqueSceneCopyTextures() noexcept;
    [[nodiscard]] bool ensureOpaqueSceneCopyTextures(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                     SDL_GPUTextureFormat colorFormat) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUGraphicsPipeline* hdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* depthCopyPipeline_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTexture* fallbackSceneColorTexture_ = nullptr;
    SDL_GPUTexture* fallbackDepthTexture_ = nullptr;
    bool fallbackTexturesInitialized_ = false;
    bool hasPendingFallbackTextureInitialization_ = false;
    SDL_GPUTexture* opaqueSceneCopyTexture_ = nullptr;
    SDL_GPUTexture* opaqueDepthCopyTexture_ = nullptr;
    SDL_GPUTextureFormat copyColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t copyWidthPixels_ = 0U;
    std::uint32_t copyHeightPixels_ = 0U;
};

} // namespace world
} // namespace derivean::render
