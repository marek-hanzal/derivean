#pragma once

#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/VisibilityBufferResourceHelpers.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace sparseSdf {
class SparseSignedDistanceRenderer;
} // namespace sparseSdf

namespace world {
class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class ScreenSpaceAmbientOcclusion;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace visibilityBuffer {

// RAII owner for the portable Unified Visibility Buffer (R32G32_UINT payload + D32_FLOAT hardware depth +
// RWStructuredBuffer<uint> merged depth + compact 48 B/px ResolvedSurfaceSample) and the Single Fullscreen Deferred
// Shading Pass with direct hardware SV_Depth export.
class VisibilityBufferRenderer final {
  public:
    VisibilityBufferRenderer() = default;
    ~VisibilityBufferRenderer();
    VisibilityBufferRenderer(const VisibilityBufferRenderer&) = delete;
    VisibilityBufferRenderer& operator=(const VisibilityBufferRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;
    [[nodiscard]] bool ensureSurfelWinnerBuffer() noexcept;

    [[nodiscard]] std::vector<VisibilityDrawRecord>& scratchDrawRecords() noexcept {
        return scratchDrawRecords_;
    }

    [[nodiscard]] bool uploadDrawRecords(SDL_GPUCommandBuffer* commandBuffer,
                                         std::span<const VisibilityDrawRecord> drawRecords) noexcept;

    [[nodiscard]] SDL_GPURenderPass* beginVisibilityRenderPass(SDL_GPUCommandBuffer* commandBuffer,
                                                               const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] bool recordSyncVisibilityDepthPass(SDL_GPUCommandBuffer* commandBuffer,
                                                     const VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept;

    [[nodiscard]] bool recordResolveVisibilitySurfacePass(SDL_GPUCommandBuffer* commandBuffer,
                                                          const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                          const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                          const VisibilityChannelBindings& channelBindings,
                                                          bool preservePreResolvedSamples = false) noexcept;

    void recordDeferredSurfaceShadingDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                          const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                          const world::PlanetSurfaceUniforms& surfaceUniforms,
                                          const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                          const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                                          const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                          const world::SurfaceLightingClipmap* surfaceClipmap,
                                          const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                          const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                                          const world::CascadeShadowRenderer* cascadeShadowRenderer,
                                          const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                                          const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer,
                                          bool useLinearHdrPipeline, bool useFastFroxelPipeline) const noexcept;

    [[nodiscard]] const VisibilityBufferPipelineSet& pipelines() const noexcept {
        return pipelines_;
    }

    [[nodiscard]] const VisibilityBufferResources& resources() const noexcept {
        return resources_;
    }

    [[nodiscard]] SDL_GPUBuffer* visibilityDepthBuffer() const noexcept {
        return resources_.visibilityDepthBuffer;
    }

    [[nodiscard]] SDL_GPUTexture* visibilityPayloadTexture() const noexcept {
        return resources_.visibilityPayloadTexture;
    }

    [[nodiscard]] SDL_GPUTexture* visibilityHardwareDepthTexture() const noexcept {
        return resources_.visibilityHardwareDepthTexture;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes() +
               static_cast<std::size_t>(drawRecordCapacityCount_) * sizeof(VisibilityDrawRecord);
    }

    [[nodiscard]] double lastVisibilityPassEncodeMilliseconds() const noexcept {
        return lastVisibilityPassEncodeMilliseconds_;
    }

    [[nodiscard]] double lastResolvePassEncodeMilliseconds() const noexcept {
        return lastResolvePassEncodeMilliseconds_;
    }

    [[nodiscard]] double lastDeferredShadingEncodeMilliseconds() const noexcept {
        return lastDeferredShadingEncodeMilliseconds_;
    }

    void setLastVisibilityPassEncodeMilliseconds(double milliseconds) noexcept {
        lastVisibilityPassEncodeMilliseconds_ = milliseconds;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    VisibilityBufferPipelineSet pipelines_{};
    VisibilityBufferResources resources_{};
    detail::VisibilityFallbackTextures fallbackTextures_{};

    SDL_GPUBuffer* drawRecordStorageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* drawRecordTransferBuffer_ = nullptr;
    std::uint32_t drawRecordCapacityCount_ = 0U;
    std::uint32_t uploadedDrawRecordCount_ = 0U;
    std::vector<VisibilityDrawRecord> scratchDrawRecords_;

    double lastVisibilityPassEncodeMilliseconds_ = 0.0;
    double lastResolvePassEncodeMilliseconds_ = 0.0;
    mutable double lastDeferredShadingEncodeMilliseconds_ = 0.0;
};

} // namespace visibilityBuffer
} // namespace derivean::render
