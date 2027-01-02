#pragma once

#include "terrain-bounce/constant/TerrainBounceConstants.hpp"
#include "terrain-bounce/schema/TerrainBounceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
struct PlanetSurfacePreparedFrame;
class SurfaceLightingClipmap;
class VolumetricPlumeRenderer;
} // namespace world

namespace terrainBounce {

// RAII GPU service owning the 64x64 RGBA16F Terrain-to-Cloud Bounce Radiance Map (32 KiB, ~0.04 ms/frame):
// couples SurfaceLightingClipmap outgoing terrain radiance/albedo/thermal emission and active lava/impact plumes
// into volumetric cloud undersides and lower boundary fog with zero hardcoded biome branches ("Ice Blink", golden
// sunlit desert, dark ocean "Water Sky", and fiery crimson lava underglow).
// References: Warren (2019); Hudson & Warren (2007); Key et al. (2001); Malinka et al. (2016) (docs/credits.md).
class TerrainBounceRadianceMap final {
  public:
    TerrainBounceRadianceMap() = default;
    ~TerrainBounceRadianceMap();
    TerrainBounceRadianceMap(const TerrainBounceRadianceMap&) = delete;
    TerrainBounceRadianceMap& operator=(const TerrainBounceRadianceMap&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool update(SDL_GPUCommandBuffer* commandBuffer,
                              const world::PlanetSurfacePreparedFrame& preparedFrame,
                              const world::SurfaceLightingClipmap* surfaceClipmap,
                              const world::VolumetricPlumeRenderer* volumetricPlumeRenderer) noexcept;

    [[nodiscard]] SDL_GPUTexture* radianceTexture() const noexcept {
        return radianceTexture_ != nullptr ? radianceTexture_ : fallbackZeroTexture_;
    }

    [[nodiscard]] SDL_GPUSampler* linearClampSampler() const noexcept {
        return linearClampSampler_;
    }

    [[nodiscard]] const TerrainBounceSamplingUniforms& samplingUniforms() const noexcept {
        return samplingUniforms_;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return samplingUniforms_.originChartAndInverseExtentMeters.w > 0.5f && radianceTexture_ != nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        std::size_t totalBytes = 0U;
        if (radianceTexture_ != nullptr) {
            totalBytes += static_cast<std::size_t>(terrainBounceMapResolutionTexels) *
                          static_cast<std::size_t>(terrainBounceMapResolutionTexels) * terrainBounceBytesPerTexel;
        }
        if (fallbackZeroTexture_ != nullptr) {
            totalBytes += terrainBounceBytesPerTexel;
        }
        return totalBytes;
    }

    [[nodiscard]] double lastBakeEncodeMilliseconds() const noexcept {
        return lastBakeEncodeMilliseconds_;
    }

  private:
    [[nodiscard]] bool ensureRadianceTextureAllocated() noexcept;
    [[nodiscard]] bool ensureFallbackZeroInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* bakePipeline_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUTexture* radianceTexture_ = nullptr;
    SDL_GPUTexture* fallbackZeroTexture_ = nullptr;
    SDL_GPUTexture* fallbackClipmapArrayTexture_ = nullptr;
    TerrainBounceSamplingUniforms samplingUniforms_{};
    TerrainBounceSamplingUniforms committedSamplingUniforms_{};
    bool fallbackInitialized_ = false;
    bool pendingFallbackInitialization_ = false;
    bool hasPendingFrame_ = false;
    double lastBakeEncodeMilliseconds_ = 0.0;
};

} // namespace terrainBounce
} // namespace derivean::render
