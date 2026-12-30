#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sdf-global-illumination/fn/SdfGlobalIlluminationResourceHelpers.hpp"
#include "sdf-global-illumination/schema/SdfGlobalIlluminationResources.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingPreparedFrame.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace sparseSdf {
class SparseSignedDistanceRenderer;
} // namespace sparseSdf

namespace temporalAntialiasing {
class TemporalAntialiasingRenderer;
} // namespace temporalAntialiasing

namespace world {
class SurfaceLightingClipmap;
} // namespace world

namespace sdfGlobalIllumination {

// RAII GPU service owning the half-resolution Band A (0..142 m) 1-bounce 3D SDF cone-traced global illumination
// compute pipelines, ping-pong RGBA16F indirect radiance + sky-visibility history, packed R32_UINT normal/depth
// guide textures, and combined spatial-temporal bilateral denoising synchronized with #620 motion vectors.
class SdfGlobalIlluminationRenderer final {
  public:
    SdfGlobalIlluminationRenderer() = default;
    ~SdfGlobalIlluminationRenderer();
    SdfGlobalIlluminationRenderer(const SdfGlobalIlluminationRenderer&) = delete;
    SdfGlobalIlluminationRenderer& operator=(const SdfGlobalIlluminationRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void setInactive() noexcept;
    void invalidateHistory() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool recordPasses(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer,
        const world::SurfaceLightingClipmap* surfaceClipmap,
        const temporalAntialiasing::TemporalAntialiasingPreparedFrame& temporalFrame,
        const temporalAntialiasing::TemporalAntialiasingRenderer* temporalAntialiasingRenderer) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && tracePipeline_ != nullptr && filterPipeline_ != nullptr &&
               linearClampSampler_ != nullptr && nearestClampSampler_ != nullptr &&
               fallbacks_.neutralRadianceTexture2d != nullptr;
    }

    [[nodiscard]] bool isActiveThisFrame() const noexcept {
        return activeThisFrame_ && activeResolvedTexture_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* resolvedTexture() const noexcept {
        return activeThisFrame_ && activeResolvedTexture_ != nullptr ? activeResolvedTexture_
                                                                     : fallbacks_.neutralRadianceTexture2d;
    }

    [[nodiscard]] SDL_GPUTexture* rawTexture() const noexcept {
        return activeThisFrame_ && resources_.rawRadianceAndSkyTexture != nullptr ? resources_.rawRadianceAndSkyTexture
                                                                                  : fallbacks_.neutralRadianceTexture2d;
    }

    [[nodiscard]] glm::vec2 samplingCoordinateScale() const noexcept {
        if (!isActiveThisFrame() || resources_.halfWidthPixels == 0U || resources_.halfHeightPixels == 0U) {
            return {0.0f, 0.0f};
        }
        return {
            0.5f / static_cast<float>(resources_.halfWidthPixels),
            0.5f / static_cast<float>(resources_.halfHeightPixels),
        };
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes();
    }

    [[nodiscard]] double lastTraceEncodeMilliseconds() const noexcept {
        return lastTraceEncodeMilliseconds_;
    }

    [[nodiscard]] double lastFilterEncodeMilliseconds() const noexcept {
        return lastFilterEncodeMilliseconds_;
    }

    [[nodiscard]] double lastTotalEncodeMilliseconds() const noexcept {
        return lastTraceEncodeMilliseconds_ + lastFilterEncodeMilliseconds_;
    }

    [[nodiscard]] std::uint32_t halfWidthPixels() const noexcept {
        return resources_.halfWidthPixels;
    }

    [[nodiscard]] std::uint32_t halfHeightPixels() const noexcept {
        return resources_.halfHeightPixels;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* tracePipeline_ = nullptr;
    SDL_GPUComputePipeline* filterPipeline_ = nullptr;
    detail::SdfGlobalIlluminationFallbackTextures fallbacks_{};
    SdfGlobalIlluminationResources resources_{};

    std::uint32_t committedWriteSlotIndex_ = 0U;
    std::uint32_t committedFrameSequenceIndex_ = 0U;
    bool hasCommittedHistory_ = false;

    bool hasPendingCommit_ = false;
    std::uint32_t pendingWriteSlotIndex_ = 0U;
    std::uint32_t pendingFrameSequenceIndex_ = 0U;

    bool activeThisFrame_ = false;
    SDL_GPUTexture* activeResolvedTexture_ = nullptr;
    double lastTraceEncodeMilliseconds_ = 0.0;
    double lastFilterEncodeMilliseconds_ = 0.0;
};

} // namespace sdfGlobalIllumination
} // namespace derivean::render
