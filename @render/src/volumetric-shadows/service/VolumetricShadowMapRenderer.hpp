#pragma once

#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"
#include "volumetric-shadows/schema/VolumetricShadowMapUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace terrainBounce {
struct TerrainBounceSamplingUniforms;
} // namespace terrainBounce

namespace volumetricClouds {
class VolumetricCloudAdvectionGrid;
} // namespace volumetricClouds

namespace world {
struct PlanetSurfacePreparedFrame;
class VolumetricCloudNoiseTextures;
class VolumetricPlumeRenderer;
} // namespace world

namespace volumetricShadows {

// RAII GPU service owning the 2-cascade 256x256x2 2-channel Exponential / Beer Volumetric Shadow Map (512.25 KiB
// single storage buffer, ~0.15 ms/frame): encodes light-space (frontSurfaceDepth, totalOpticalDepth) across
// multi-layer clouds, 3D GPU advected clouds, and active VolumetricPlumes for terrain, water, god rays, plumes,
// clipmap GI, and cloud-to-cloud shadowing.
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020) (docs/credits.md).
class VolumetricShadowMapRenderer final {
  public:
    VolumetricShadowMapRenderer() = default;
    ~VolumetricShadowMapRenderer();
    VolumetricShadowMapRenderer(const VolumetricShadowMapRenderer&) = delete;
    VolumetricShadowMapRenderer& operator=(const VolumetricShadowMapRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool update(SDL_GPUCommandBuffer* commandBuffer,
                              const world::PlanetSurfacePreparedFrame& preparedFrame,
                              const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
                              const volumetricClouds::VolumetricCloudAdvectionGrid* advectionGrid,
                              const terrainBounce::TerrainBounceSamplingUniforms& terrainBounceSampling,
                              const world::VolumetricPlumeRenderer* volumetricPlumeRenderer, bool clayGeometryMode,
                              SDL_GPUTexture* terrainBounceRadianceTexture = nullptr) noexcept;

    [[nodiscard]] SDL_GPUBuffer* shadowMapStorageBuffer() const noexcept {
        return (isActiveForCurrentFrame_ && shadowMapBuffer_ != nullptr) ? shadowMapBuffer_ : fallbackInactiveBuffer_;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return isActiveForCurrentFrame_ && shadowMapBuffer_ != nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        std::size_t totalBytes = 0U;
        if (shadowMapBuffer_ != nullptr) {
            totalBytes += volumetricBeerShadowBufferByteSize;
        }
        if (fallbackInactiveBuffer_ != nullptr) {
            totalBytes += volumetricBeerShadowFallbackBufferByteSize;
        }
        return totalBytes;
    }

    [[nodiscard]] double lastBakeEncodeMilliseconds() const noexcept {
        return lastBakeEncodeMilliseconds_;
    }

  private:
    [[nodiscard]] bool ensureShadowMapBufferAllocated() noexcept;
    [[nodiscard]] bool ensureFallbackInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* bakePipeline_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUBuffer* shadowMapBuffer_ = nullptr;
    SDL_GPUBuffer* fallbackInactiveBuffer_ = nullptr;
    SDL_GPUTexture* fallbackAdvectionVolume_ = nullptr;
    SDL_GPUTexture* fallbackTerrainBounceTexture_ = nullptr;
    bool fallbackInitialized_ = false;
    bool pendingFallbackInitialization_ = false;
    bool isActiveForCurrentFrame_ = false;
    bool committedActiveForCurrentFrame_ = false;
    bool hasPendingFrame_ = false;
    double lastBakeEncodeMilliseconds_ = 0.0;
};

} // namespace volumetricShadows
} // namespace derivean::render
