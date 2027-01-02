#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/VisibilityBufferResourceHelpers.hpp"
#include "visibility-buffer/schema/HierarchicalDepthPyramidResources.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace contactShadows {
class ContactShadowsRenderer;
} // namespace contactShadows

namespace proceduralPbrCache {
class ProceduralPbrTextureCache;
} // namespace proceduralPbrCache

namespace radianceCascades {
class RadianceCascadesRenderer;
} // namespace radianceCascades

namespace sparseSdf {
class SparseSignedDistanceRenderer;
} // namespace sparseSdf

namespace virtualShadowMaps {
class VirtualShadowMapRenderer;
} // namespace virtualShadowMaps

namespace virtualTerrainTexturing {
class VirtualTerrainTexturingRenderer;
} // namespace virtualTerrainTexturing

namespace visibilityBitmaskOcclusion {
class VisibilityBitmaskOcclusionRenderer;
} // namespace visibilityBitmaskOcclusion

namespace world {
class AtmosphereLookupTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace visibilityBuffer {

// Non-owning read-only shading inputs for the fullscreen deferred surface lighting pass.
struct DeferredSurfaceShadingBindings {
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms = nullptr;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const world::AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache = nullptr;
    const virtualShadowMaps::VirtualShadowMapRenderer* virtualShadowMapRenderer = nullptr;
    const contactShadows::ContactShadowsRenderer* contactShadowsRenderer = nullptr;
    const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer* visibilityBitmaskOcclusionRenderer = nullptr;
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer = nullptr;
    const radianceCascades::RadianceCascadesRenderer* radianceCascadesRenderer = nullptr;
};

// RAII owner for the portable Unified Visibility Buffer (R32G32_UINT payload + D32_FLOAT hardware depth +
// RWStructuredBuffer<uint> merged depth + compact 32 B/px ResolvedSurfaceSample), shared Reversed-Z Hi-Z occlusion
// pyramid (reused by #617 GPU Meshlets and #616 3D Surfels), and the Single Fullscreen Deferred Shading Pass.
class VisibilityBufferRenderer final {
  public:
    VisibilityBufferRenderer() = default;
    ~VisibilityBufferRenderer();
    VisibilityBufferRenderer(const VisibilityBufferRenderer&) = delete;
    VisibilityBufferRenderer& operator=(const VisibilityBufferRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                       const VisibilityBufferTransientOverrides& transientOverrides = {}) noexcept;
    [[nodiscard]] bool ensureSurfelWinnerBuffer() noexcept;

    [[nodiscard]] bool initializeFallbackTexturesOnce(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    [[nodiscard]] SDL_GPURenderPass* beginVisibilityRenderPass(SDL_GPUCommandBuffer* commandBuffer,
                                                               const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] SDL_GPURenderPass* beginVisibilityOverlayRenderPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                      const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] bool recordSyncVisibilityDepthPass(SDL_GPUCommandBuffer* commandBuffer,
                                                     const VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept;

    [[nodiscard]] bool recordBuildHiZPyramidPass(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    void stageHiZFrameCommit(const glm::mat4& viewProjectionMatrix, const glm::vec3& eyeProjectedMeters,
                             const glm::vec3& cameraLookUnit, const world::SurfaceFrameIdentity& frameIdentity,
                             const std::optional<SDL_Rect>& viewport) noexcept;

    void invalidateHiZHistory() noexcept;

    [[nodiscard]] bool hasValidPreviousHiZ(const world::SurfaceFrameIdentity& currentFrameIdentity,
                                           const glm::vec3& currentEyeProjectedMeters,
                                           const glm::vec3& currentCameraLookUnit,
                                           const std::optional<SDL_Rect>& currentViewport,
                                           std::uint32_t targetWidthPixels,
                                           std::uint32_t targetHeightPixels) const noexcept;

    [[nodiscard]] bool recordResolveVisibilitySurfacePass(SDL_GPUCommandBuffer* commandBuffer,
                                                          const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                          const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                          const VisibilityChannelBindings& channelBindings,
                                                          bool classifyDeferredTiles = true) noexcept;

    [[nodiscard]] bool recordClassifyDeferredShadingTilesPass(
        SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer =
            nullptr) noexcept;

    void recordDeferredSurfaceShadingDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                          const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                          const world::PlanetSurfaceUniforms& surfaceUniforms,
                                          const DeferredSurfaceShadingBindings& bindings, bool useLinearHdrPipeline,
                                          bool useFastFroxelPipeline, bool useTileClassification = true) const noexcept;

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

    [[nodiscard]] SDL_GPUTexture* hiZPyramidTexture() const noexcept {
        return hiZResources_.pyramidTexture;
    }

    [[nodiscard]] std::uint32_t hiZPyramidMipCount() const noexcept {
        return hiZResources_.mipCount;
    }

    [[nodiscard]] std::uint32_t hiZWidthPixels() const noexcept {
        return hiZResources_.widthPixels;
    }

    [[nodiscard]] std::uint32_t hiZHeightPixels() const noexcept {
        return hiZResources_.heightPixels;
    }

    [[nodiscard]] const glm::mat4& hiZPreviousViewProjectionMatrix() const noexcept {
        return hiZResources_.previousViewProjectionMatrix;
    }

    [[nodiscard]] const glm::vec3& hiZPreviousEyeProjectedMeters() const noexcept {
        return hiZResources_.previousEyeProjectedMeters;
    }

    [[nodiscard]] const glm::vec3& hiZPreviousCameraLookUnit() const noexcept {
        return hiZResources_.previousCameraLookUnit;
    }

    [[nodiscard]] const std::optional<SDL_Rect>& hiZPreviousViewport() const noexcept {
        return hiZResources_.previousViewport;
    }

    [[nodiscard]] std::size_t hiZAllocatedGpuBytes() const noexcept {
        return hiZResources_.allocatedGpuBytes();
    }

    [[nodiscard]] double lastHiZBuildEncodeMilliseconds() const noexcept {
        return hiZResources_.lastBuildEncodeMilliseconds;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes() + hiZResources_.allocatedGpuBytes();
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
    [[nodiscard]] SDL_GPURenderPass* beginVisibilityPassWithLoadOp(SDL_GPUCommandBuffer* commandBuffer,
                                                                   const std::optional<SDL_Rect>& viewport,
                                                                   SDL_GPULoadOp loadOperation) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    VisibilityBufferPipelineSet pipelines_{};
    VisibilityBufferResources resources_{};
    HierarchicalDepthPyramidResources hiZResources_{};
    detail::VisibilityFallbackTextures fallbackTextures_{};

    double lastVisibilityPassEncodeMilliseconds_ = 0.0;
    double lastResolvePassEncodeMilliseconds_ = 0.0;
    mutable double lastDeferredShadingEncodeMilliseconds_ = 0.0;
    bool hasValidTileClassification_ = false;
};

} // namespace visibilityBuffer
} // namespace derivean::render
