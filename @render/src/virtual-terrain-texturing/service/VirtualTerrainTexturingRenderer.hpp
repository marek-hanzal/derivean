#pragma once

#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/fn/BuildVirtualTerrainTexturingUniforms.hpp"
#include "virtual-terrain-texturing/fn/TrackVirtualTerrainSurfaceMutations.hpp"
#include "virtual-terrain-texturing/fn/VirtualTerrainCompressedBatchHelpers.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingPipelineSet.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingResources.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingTelemetry.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace unifiedMemory {
class UnifiedMemoryUploadRing;
} // namespace unifiedMemory

namespace virtualTerrainTexturing {

// RAII owner for Sparse Virtual Terrain Texturing (SVT) with two persistent 3584x2048 physical page atlases
// (448 x 128x128 border-padded pages): hardware BC7_RGBA_UNORM (14.00 MiB, ~16.56 MiB total including scratch/staging)
// with 1-pass runtime GPU BC7 Mode 6 + Mode 5 compute compression and clean automatic RGBA8_UNORM fallback, 12 toroidal
// chart clipmap levels (0.02 m .. 40.96 m/texel, 0 m .. 39.3 km), deterministic LRU allocation, steady-frame zero-work
// reuse, and triple-buffered async readback/upload streaming.
class VirtualTerrainTexturingRenderer final {
  public:
    VirtualTerrainTexturingRenderer() = default;
    ~VirtualTerrainTexturingRenderer();
    VirtualTerrainTexturingRenderer(const VirtualTerrainTexturingRenderer&) = delete;
    VirtualTerrainTexturingRenderer& operator=(const VirtualTerrainTexturingRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    // Invalidates only virtual terrain pages whose border-padded bounds overlap the anchor-space sphere.
    void invalidateWorldRegion(const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept;
    void invalidateAllPages() noexcept;

    // Forces uncompressed RGBA8_UNORM physical atlases (used by automated BC7 vs RGBA8 parity/PSNR contract tests).
    void setForceUncompressedAtlas(bool forceUncompressed) noexcept;

    // Dispatches isolated BC7 compute compression on baked scratch pages (for exact GPU ms/page contract benchmarks).
    [[nodiscard]] bool recordStandaloneBc7ScratchCompressionPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                 std::uint32_t pageCount) const noexcept;

    void resetFrameInactive() noexcept {
        activeForCurrentFrame_ = false;
        hasPendingSubmission_ = false;
        currentUniforms_ = {};
        telemetry_.active = false;
        telemetry_.svtPassMilliseconds = 0.0;
    }

    [[nodiscard]] bool prepareAndRecordPasses(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
        const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
        SDL_GPUBuffer* resolvedSurfaceBuffer,
        const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer,
        const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings,
        const proceduralPbrCache::ProceduralPbrTextureCache& proceduralPbrTextureCache, bool allowProgressiveStreaming,
        const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion = {},
        SDL_GPUBuffer* externalDirtyPageWorkListBuffer = nullptr) noexcept;

    // Synchronously harvests in-flight GPU counter/BC7 readbacks (for deterministic GPU contract tests & benchmarks).
    [[nodiscard]] VirtualTerrainTexturingTelemetry readbackTelemetrySynchronously() noexcept;

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeForCurrentFrame_ && resources_.isReady();
    }

    [[nodiscard]] bool hasPendingProgressivePages() const noexcept {
        return activeForCurrentFrame_ && (telemetry_.pendingBudgetDeferredPages > 0U || readyUploadCount_ > 0U ||
                                          hasPendingCompressedReadbacks());
    }

    [[nodiscard]] SDL_GPUTexture* albedoRoughnessAtlasTexture() const noexcept {
        return resources_.albedoRoughnessAtlasTexture;
    }

    [[nodiscard]] SDL_GPUTexture* normalDetailAtlasTexture() const noexcept {
        return resources_.normalDetailAtlasTexture;
    }

    [[nodiscard]] SDL_GPUBuffer* stateStorageBuffer() const noexcept {
        return resources_.stateStorageBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* virtualPageTableBuffer() const noexcept {
        return resources_.virtualPageTableBuffer;
    }

    [[nodiscard]] VirtualTerrainTexturingTelemetry telemetry() const noexcept {
        return telemetry_;
    }

    [[nodiscard]] bool compressedAtlasEnabled() const noexcept {
        return resources_.compressedAtlasEnabled;
    }

    [[nodiscard]] SDL_GPUTextureFormat physicalAtlasFormat() const noexcept {
        return resources_.physicalAtlasFormat;
    }

    [[nodiscard]] std::size_t physicalAtlasGpuBytes() const noexcept {
        return resources_.physicalAtlasGpuBytes;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] std::uint64_t resourceAllocationCount() const noexcept {
        return resources_.allocationCount;
    }

    [[nodiscard]] double lastEncodeMilliseconds() const noexcept {
        return telemetry_.svtPassMilliseconds;
    }

  private:
    struct StagedColdDrainSnapshot {
        world::PlanetSurfaceUniforms surfaceUniforms{};
        terrain::sparseSdf::SparseSdfGridUniforms sparseSdfGridUniforms{};
        proceduralPbrCache::ProceduralPbrCacheUniforms proceduralPbrCacheUniforms{};
        terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoBindings{};
        SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
        SDL_GPUBuffer* stackRecipesBuffer = nullptr;
        SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
        SDL_GPUTexture* proceduralPbrAlbedoHeightArray = nullptr;
        SDL_GPUTexture* proceduralPbrNormalRoughnessOcclusionArray = nullptr;
        SDL_GPUSampler* proceduralPbrAnisotropicSampler = nullptr;
        bool valid = false;
    };

    [[nodiscard]] bool hasPendingCompressedReadbacks() const noexcept;
    void applyCounterWords(const std::array<std::uint32_t, virtualTerrainCounterWordCount>& words) noexcept;
    void harvestTelemetrySlot(VirtualTerrainTelemetrySlot& slot) noexcept;
    void enqueueTelemetryReadback() noexcept;
    void flushPendingCompressedReadbacksSynchronously() noexcept;
    void refreshResourceTelemetryFields() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    VirtualTerrainTexturingPipelineSet pipelines_{};
    VirtualTerrainTexturingResources resources_{};
    VirtualTerrainCacheEpochState committedEpoch_{};
    VirtualTerrainCacheEpochState stagedEpoch_{};
    VirtualTerrainTexturingUniforms currentUniforms_{};
    VirtualTerrainTexturingUniforms committedStateStorageUniforms_{};
    VirtualTerrainTexturingUniforms stagedStateStorageUniforms_{};
    VirtualTerrainTexturingTelemetry telemetry_{};

    std::array<VirtualTerrainInvalidationRegion, virtualTerrainMaximumInvalidationRegions> pendingRegions_{};
    std::uint32_t pendingRegionCount_ = 0U;
    std::uint32_t stagedConsumedRegionCount_ = 0U;
    detail::VirtualTerrainSurfaceMutationCursor mutationCursor_{};
    std::uint32_t nextTelemetrySlotIndex_ = 0U;

    std::array<VirtualTerrainPendingCompressedPageDescriptor, virtualTerrainMaximumCompressedUploadCommits>
        readyUploadDescriptors_{};
    std::uint32_t readyUploadCount_ = 0U;
    std::uint32_t stagedConsumedUploadCount_ = 0U;
    std::uint64_t invalidationEpoch_ = 1U;
    StagedColdDrainSnapshot stagedColdDrainSnapshot_{};

    glm::mat4 committedViewProjection_{0.0f};
    glm::vec3 committedObserverAnchor_{0.0f, 0.0f, 0.0f};
    glm::uvec2 committedViewportExtent_{0U, 0U};
    glm::uvec4 committedViewportTargetAndOrigin_{0U, 0U, 0U, 0U};
    std::array<glm::ivec4, virtualTerrainClipmapLevelCount> committedClipmapMinimumPages_{};
    glm::mat4 stagedViewProjection_{0.0f};
    glm::vec3 stagedObserverAnchor_{0.0f, 0.0f, 0.0f};
    glm::uvec2 stagedViewportExtent_{0U, 0U};
    glm::uvec4 stagedViewportTargetAndOrigin_{0U, 0U, 0U, 0U};
    std::array<glm::ivec4, virtualTerrainClipmapLevelCount> stagedClipmapMinimumPages_{};
    std::uint32_t lastChangeFrameIndex_ = 0U;
    std::uint32_t stagedChangeFrameIndex_ = 0U;
    std::uint32_t lastHarvestedFrameIndex_ = 0U;
    std::uint32_t lastHarvestedDirtyOrDeferredCount_ = 1U;
    bool forceUncompressedAtlas_ = false;
    bool hasCommittedPose_ = false;
    bool hasCommittedStateStorageUniforms_ = false;
    bool hasPendingStateStorageUpload_ = false;
    bool forceFullInvalidation_ = false;
    bool stagedFullInvalidation_ = false;
    bool stagedAllowProgressiveStreaming_ = true;
    bool stagedSkippedSteadyPasses_ = false;
    bool hasPendingSubmission_ = false;
    bool activeForCurrentFrame_ = false;
};

} // namespace virtualTerrainTexturing
} // namespace derivean::render
