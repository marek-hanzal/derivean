// Cohesive RAII GPU service header (254 lines): declares Visibility Buffer targets, Hi-Z pyramid, deferred tile
// classification (including merged compute-pass dispatch hooks), coarse VRS, and deferred surface shading APIs.
#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/VisibilityBufferResourceHelpers.hpp"
#include "visibility-buffer/schema/DeferredSurfaceShadingBindings.hpp"
#include "visibility-buffer/schema/HierarchicalDepthPyramidResources.hpp"
#include "visibility-buffer/schema/VariableRateShadingClassificationInputs.hpp"
#include "visibility-buffer/schema/VariableRateShadingTelemetry.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/schema/VisibilityPreviousCameraHistory.hpp"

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

namespace visibilityBuffer {

// RAII owner for the portable Unified Visibility Buffer (R32G32_UINT payload + D32_FLOAT hardware depth +
// RWStructuredBuffer<uint> merged depth + compact 32 B/px ResolvedSurfaceSample), shared Reversed-Z Hi-Z occlusion
// pyramid, 32x32 TBDR SIMD tile classification with Motion- & Fog-Guided 2x2 Variable Rate Shading (VRS), and deferred
// shading passes.
class VisibilityBufferRenderer final {
  public:
    VisibilityBufferRenderer() = default;
    ~VisibilityBufferRenderer();
    VisibilityBufferRenderer(const VisibilityBufferRenderer&) = delete;
    VisibilityBufferRenderer& operator=(const VisibilityBufferRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    [[nodiscard]] bool ensurePersistentCoreBuffers(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;
    [[nodiscard]] bool ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                       const VisibilityBufferTransientOverrides& transientOverrides = {}) noexcept;
    [[nodiscard]] bool ensureSoftwareVisibilityBuffer() noexcept;
    [[nodiscard]] bool ensureSurfelWinnerBuffer() noexcept;

    [[nodiscard]] bool initializeFallbackTexturesOnce(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    [[nodiscard]] SDL_GPURenderPass* beginVisibilityRenderPass(SDL_GPUCommandBuffer* commandBuffer,
                                                               const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] SDL_GPURenderPass* beginVisibilityOverlayRenderPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                      const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] bool recordSyncVisibilityDepthPass(SDL_GPUCommandBuffer* commandBuffer,
                                                     const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                     SDL_GPUBuffer* softwareVisibilityBufferOverride = nullptr,
                                                     SDL_GPUBuffer* softwareRasterIndirectCommandsBuffer = nullptr,
                                                     std::uint32_t softwareCountWordOffset = 0U) noexcept;

    [[nodiscard]] bool recordBuildHiZPyramidPass(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    void stageHiZFrameCommit(const glm::mat4& viewProjectionMatrix, const glm::vec3& eyeProjectedMeters,
                             const glm::vec3& cameraLookUnit, const world::SurfaceFrameIdentity& frameIdentity,
                             const std::optional<SDL_Rect>& viewport) noexcept;

    void stageCameraMotionHistory(const glm::mat4& unjitteredViewProjectionMatrix, const glm::vec3& eyeProjectedMeters,
                                  const glm::vec3& cameraLookUnit,
                                  const world::SurfaceFrameIdentity& frameIdentity) noexcept;

    void invalidateHiZHistory() noexcept;

    [[nodiscard]] bool hasValidPreviousHiZ(const world::SurfaceFrameIdentity& currentFrameIdentity,
                                           const glm::vec3& currentEyeProjectedMeters,
                                           const glm::vec3& currentCameraLookUnit,
                                           const std::optional<SDL_Rect>& currentViewport,
                                           std::uint32_t targetWidthPixels,
                                           std::uint32_t targetHeightPixels) const noexcept;

    [[nodiscard]] bool hasValidPreviousCameraMotion(const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                    const glm::vec3& currentEyeProjectedMeters,
                                                    const glm::vec3& currentCameraLookUnit) const noexcept;

    [[nodiscard]] bool recordResolveVisibilitySurfacePass(SDL_GPUCommandBuffer* commandBuffer,
                                                          const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                          const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                          const VisibilityChannelBindings& channelBindings,
                                                          bool classifyDeferredTiles = true) noexcept;

    [[nodiscard]] bool canClassifyDeferredShadingTiles() const noexcept;

    void dispatchResetDeferredTileClassificationIntoComputePass(SDL_GPUComputePass* computePass) const noexcept;

    [[nodiscard]] bool dispatchClassifyDeferredShadingTilesIntoComputePass(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass,
        const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
        const VariableRateShadingClassificationInputs& variableRateInputs) noexcept;

    void finishDeferredTileClassificationCopyPass(SDL_GPUCommandBuffer* commandBuffer,
                                                  bool captureTelemetryCounters) const noexcept;

    [[nodiscard]] bool recordClassifyDeferredShadingTilesPass(
        SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer = nullptr,
        const VariableRateShadingClassificationInputs& variableRateInputs = {}) noexcept;

    [[nodiscard]] bool recordCoarseVariableRateShadingPass(SDL_GPUCommandBuffer* commandBuffer,
                                                           const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                           const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                           const DeferredSurfaceShadingBindings& bindings) noexcept;

    void recordDeferredSurfaceShadingDraw(
        SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
        const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const DeferredSurfaceShadingBindings& bindings, bool useLinearHdrPipeline, bool useFastFroxelPipeline,
        bool useTileClassification = true,
        SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID) const noexcept;

    [[nodiscard]] VariableRateShadingTelemetry readbackVariableRateShadingTelemetrySynchronously() noexcept;

    [[nodiscard]] VariableRateShadingTelemetry variableRateShadingTelemetry() const noexcept {
        return variableRateTelemetry_;
    }

    [[nodiscard]] const VisibilityBufferPipelineSet& pipelines() const noexcept {
        return pipelines_;
    }

    [[nodiscard]] const VisibilityBufferResources& resources() const noexcept {
        return resources_;
    }

    [[nodiscard]] SDL_GPUBuffer* visibilityDepthBuffer() const noexcept {
        return resources_.visibilityDepthBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* softwareVisibilityBuffer() const noexcept {
        return resources_.softwareVisibilityBuffer;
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

    [[nodiscard]] const glm::mat4& previousCameraUnjitteredViewProjection() const noexcept {
        return previousCameraHistory_.previousUnjitteredViewProjection;
    }

    [[nodiscard]] const glm::vec3& previousCameraEyeProjectedMeters() const noexcept {
        return previousCameraHistory_.previousEyeProjectedMeters;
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

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    VisibilityBufferPipelineSet pipelines_{};
    VisibilityBufferResources resources_{};
    HierarchicalDepthPyramidResources hiZResources_{};
    VisibilityPreviousCameraHistory previousCameraHistory_{};
    detail::VisibilityFallbackTextures fallbackTextures_{};

    VariableRateShadingTelemetry variableRateTelemetry_{};
    std::uint32_t nextVariableRateTelemetrySlotIndex_ = 0U;
    double lastVisibilityPassEncodeMilliseconds_ = 0.0;
    double lastResolvePassEncodeMilliseconds_ = 0.0;
    mutable double lastDeferredShadingEncodeMilliseconds_ = 0.0;
    bool hasValidTileClassification_ = false;
    bool hasPreparedCoarseVrsPass_ = false;
    bool hasPendingVariableRateTelemetrySnapshot_ = false;
};

} // namespace visibilityBuffer
} // namespace derivean::render
