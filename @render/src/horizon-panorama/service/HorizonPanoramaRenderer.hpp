#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/schema/HorizonPanoramaCacheState.hpp"
#include "horizon-panorama/schema/HorizonPanoramaResources.hpp"
#include "horizon-panorama/schema/HorizonPanoramaTelemetry.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
class VolumetricCloudNoiseTextures;
} // namespace world

namespace terrainBounce {
class TerrainBounceRadianceMap;
} // namespace terrainBounce

namespace horizonPanorama {

// RAII owner for the amortized 50-250 km panoramic horizon cache (2048x192 RGBA16F linear HDR radiance + R32_FLOAT
// radial distance, 1/12-azimuth compute slice updates, and Reverse-Z fullscreen composite behind live 0-50 km terrain).
class HorizonPanoramaRenderer final {
  public:
    HorizonPanoramaRenderer() = default;
    ~HorizonPanoramaRenderer();
    HorizonPanoramaRenderer(const HorizonPanoramaRenderer&) = delete;
    HorizonPanoramaRenderer& operator=(const HorizonPanoramaRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    [[nodiscard]] bool prepareAndUpdateSlices(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
        SDL_GPUTexture* atmosphereDirectTransmittanceTexture,
        const world::AtmosphereLookupSamplingUniforms& atmosphereLookupUniforms,
        const world::SurfaceFrameIdentity& frameIdentity, std::uint32_t dirtyClipmapRingMask,
        bool allowProgressiveSliceStreaming, const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr,
        const terrainBounce::TerrainBounceRadianceMap* terrainBounceRadianceMap = nullptr) noexcept;

    void drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                       const world::PlanetSurfaceUniforms& surfaceUniforms, const glm::vec3& cameraLookUnit,
                       SDL_GPUBuffer* visibilityDepthBuffer, bool hasLiveVisibilityDepth, bool useLinearHdrPipeline,
                       SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID) const noexcept;

    // Marks all 12 slices for an amortized 12-frame rolling sweep while preserving the current observer basis.
    void invalidateForAmortizedSweep() noexcept;

    // Forces a full synchronous 360-degree rebuild on the next update call.
    void invalidateCache() noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && pipelines_.isComplete() && resources_.isComplete();
    }

    [[nodiscard]] bool isReadyForComposite() const noexcept {
        return isInitialized() && cacheState_.validSliceBitmask != 0U;
    }

    [[nodiscard]] bool hasPendingProgressiveSlices() const noexcept {
        return isInitialized() && cacheState_.remainingRollingSlices > 0U;
    }

    [[nodiscard]] HorizonPanoramaTelemetry telemetry() const noexcept {
        return telemetry_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] SDL_GPUTexture* radianceAndCoverageTexture() const noexcept {
        return resources_.radianceAndCoverageTexture;
    }

    [[nodiscard]] SDL_GPUTexture* radialDistanceTexture() const noexcept {
        return resources_.radialDistanceTexture;
    }

    [[nodiscard]] SDL_GPUBuffer* columnActivePixelCountsBuffer() const noexcept {
        return resources_.columnActivePixelCountsBuffer;
    }

    [[nodiscard]] const HorizonPanoramaCacheState& cacheState() const noexcept {
        return cacheState_;
    }

  private:
    void scheduleAsyncActivePixelReadback() noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    HorizonPanoramaPipelineSet pipelines_{};
    HorizonPanoramaResources resources_{};
    HorizonPanoramaCacheState cacheState_{};
    HorizonPanoramaCacheState pendingCacheState_{};
    bool hasPendingSubmission_ = false;
    bool pendingFallbackInitialization_ = false;
    bool pendingDispatchedSlices_ = false;
    mutable HorizonPanoramaTelemetry telemetry_{};
};

} // namespace horizonPanorama
} // namespace derivean::render
