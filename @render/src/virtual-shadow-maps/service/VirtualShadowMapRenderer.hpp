#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/fn/BuildVirtualShadowMapUniforms.hpp"
#include "virtual-shadow-maps/fn/TrackVirtualShadowSurfaceMutations.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapPipelineSet.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapResources.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapTelemetry.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace virtualShadowMaps {

// RAII owner for Clipmap Virtual Shadow Maps (VSM) with a persistent 4096x4096 D32_FLOAT physical page pool
// (1024 x 128x128 pages = 64 MiB), 10 toroidal virtual clipmap levels (0.125 m .. 65.5 km), GPU depth-buffer page
// marking, deterministic single-workgroup LRU page allocation/eviction, indirect dirty-page terrain rendering, and
// triple-buffered zero-stall async telemetry readback.
class VirtualShadowMapRenderer final {
  public:
    VirtualShadowMapRenderer() = default;
    ~VirtualShadowMapRenderer();
    VirtualShadowMapRenderer(const VirtualShadowMapRenderer&) = delete;
    VirtualShadowMapRenderer& operator=(const VirtualShadowMapRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    // Invalidates only virtual shadow pages overlapping the given 3D anchor-space sphere (terrain edit, crater, Meso).
    void invalidateWorldRegion(const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept;
    void invalidateAllPages() noexcept;

    void resetFrameInactive() noexcept {
        activeForCurrentFrame_ = false;
        hasPendingSubmission_ = false;
        currentUniforms_ = {};
        telemetry_.activeLightSelector = virtualShadowLightSelectorNone;
        telemetry_.virtualShadowMapPassMilliseconds = 0.0;
    }

    [[nodiscard]] bool prepareAndRecordComputePasses(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
        const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
        const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer, bool allowProgressiveStreaming,
        SDL_GPUBuffer* externalDirtyPageWorkListBuffer = nullptr,
        SDL_GPUBuffer* externalPatchPageDrawPairsBuffer = nullptr) noexcept;

    [[nodiscard]] bool recordShadowRenderPass(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer) noexcept;

    [[nodiscard]] bool prepareAndRecordPasses(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
        const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
        const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer, bool allowProgressiveStreaming,
        SDL_GPUBuffer* externalDirtyPageWorkListBuffer = nullptr,
        SDL_GPUBuffer* externalPatchPageDrawPairsBuffer = nullptr) noexcept;

    // Synchronously downloads the latest committed GPU counters (for deterministic GPU contract tests & benchmarks).
    [[nodiscard]] VirtualShadowMapTelemetry readbackTelemetrySynchronously() noexcept;

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeForCurrentFrame_ && resources_.isComplete();
    }

    [[nodiscard]] SDL_GPUTexture* physicalPagePoolTexture() const noexcept {
        return resources_.physicalPagePoolTexture;
    }

    [[nodiscard]] SDL_GPUBuffer* virtualPageTableBuffer() const noexcept {
        return resources_.virtualPageTableBuffer;
    }

    [[nodiscard]] const VirtualShadowMapUniforms& currentUniforms() const noexcept {
        return currentUniforms_;
    }

    [[nodiscard]] VirtualShadowMapTelemetry telemetry() const noexcept {
        return telemetry_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] double lastEncodeMilliseconds() const noexcept {
        return telemetry_.virtualShadowMapPassMilliseconds;
    }

  private:
    void applyCounterWordsToTelemetry(const std::array<std::uint32_t, virtualShadowCounterWordCount>& words) noexcept;
    void harvestTelemetryReadbackSlot(VirtualShadowTelemetryReadbackSlot& slot) noexcept;
    void enqueueAsyncTelemetryReadback() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    VirtualShadowMapPipelineSet pipelines_{};
    VirtualShadowMapResources resources_{};
    VirtualShadowCacheEpochState committedEpochState_{};
    VirtualShadowCacheEpochState stagedEpochState_{};
    VirtualShadowMapUniforms currentUniforms_{};
    VirtualShadowMapTelemetry telemetry_{};

    std::array<VirtualShadowInvalidationRegion, virtualShadowMaximumInvalidationRegions> pendingInvalidationRegions_{};
    std::uint32_t pendingInvalidationRegionCount_ = 0U;
    detail::VirtualShadowLedgerTrackingState ledgerTracking_{};
    std::uint32_t stagedConsumedInvalidationRegionCount_ = 0U;
    std::uint32_t nextTelemetryRingSlotIndex_ = 0U;
    glm::mat4 committedCameraViewProjection_{0.0f};
    glm::vec3 committedCameraObserverAnchor_{0.0f, 0.0f, 0.0f};
    glm::uvec2 committedCameraViewportExtent_{0U, 0U};
    glm::mat4 stagedCameraViewProjection_{0.0f};
    glm::vec3 stagedCameraObserverAnchor_{0.0f, 0.0f, 0.0f};
    glm::uvec2 stagedCameraViewportExtent_{0U, 0U};
    std::uint32_t lastMutationOrCameraChangeFrame_ = 0U;
    std::uint32_t stagedLastMutationOrCameraChangeFrame_ = 0U;
    std::uint32_t lastHarvestedFrameIndex_ = 0U;
    std::uint32_t lastHarvestedDirtyOrDeferredCount_ = 1U;
    bool hasCommittedCameraPose_ = false;
    bool forceFullInvalidation_ = false;
    bool physicalAtlasClearedOnce_ = false;
    bool stagedPhysicalAtlasClearedOnce_ = false;
    bool stagedFullInvalidation_ = false;
    bool stagedSkipEmptyShadowRenderPass_ = false;
    bool hasPendingShadowRenderPass_ = false;
    bool hasPendingSubmission_ = false;
    bool activeForCurrentFrame_ = false;
};

} // namespace virtualShadowMaps
} // namespace derivean::render
