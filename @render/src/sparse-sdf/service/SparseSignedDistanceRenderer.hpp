#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/SparseSdfResourceHelpers.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfIndirectionUpdate.hpp"
#include "sparse-sdf/service/CollisionBubbleReadbackController.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace unifiedMemory {
class UnifiedMemoryUploadRing;
} // namespace unifiedMemory

namespace sparseSdf {

// RAII owner for the unified 9-ring toroidal 2D ColumnContextClipmap (0.5 m .. 1,048 km, 24.75 MiB VRAM) shared across
// Band A Sparse SDF, Band B/C GPU Meshlets, GPU Fluid, and GPU SurfaceLightingClipmap bake, plus Band A (0..150 m)
// 9x9x9 R16_FLOAT Sparse 3D SDF Brick Pool (71.19 MiB), 4-ring indirection clipmaps (2.00 MiB), compute raymarching
// into Unified Visibility Buffer Channel 6, hybrid 3D SDF AO/Soft Shadows, and async 144 KB Jolt collision readback.
class SparseSignedDistanceRenderer final {
  public:
    SparseSignedDistanceRenderer() = default;
    ~SparseSignedDistanceRenderer();
    SparseSignedDistanceRenderer(const SparseSignedDistanceRenderer&) = delete;
    SparseSignedDistanceRenderer& operator=(const SparseSignedDistanceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndBakeFrame(
        SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
        const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters,
        const world::PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
        std::uint64_t landingGeneration,
        terrain::meso_evolution::LiveMesoSurfaceTilePool* liveMesoSurfaceTilePool = nullptr);

    [[nodiscard]] bool recordRaymarchVisibilityPass(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept;

    [[nodiscard]] bool recordConeLightingPass(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    void pollCompletedReadbacks() noexcept {
        collisionBubbleController_.pollCompletedReadbacks();
    }

    [[nodiscard]] bool isSupported() const noexcept {
        return supported_ && device_ != nullptr;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeForCurrentFrame_;
    }

    [[nodiscard]] bool hasValidColumnContextClipmap() const noexcept {
        return hasValidClipmapForCurrentFrame_ && gpuResources_.columnContextClipmapBuffer != nullptr;
    }

    [[nodiscard]] float activeBandACutoutRadiusMeters() const noexcept {
        return activeForCurrentFrame_ ? terrain::sparseSdf::sparseSdfBandACutoutRadiusMeters : 0.0f;
    }

    [[nodiscard]] bool hasPendingProgressiveBricks() const noexcept {
        return activeForCurrentFrame_ && brickPoolState_.hasPendingProgressiveBricks;
    }

    [[nodiscard]] bool hasPendingProgressiveClipmapRings() const noexcept {
        return clipmapState_.pendingFullRebuildRingMask != 0U;
    }

    [[nodiscard]] SDL_GPUTexture* brickAtlasTexture() const noexcept {
        return gpuResources_.brickAtlasTexture;
    }

    [[nodiscard]] SDL_GPUTexture* indirectionClipmapTexture() const noexcept {
        return gpuResources_.indirectionClipmapTexture;
    }

    [[nodiscard]] SDL_GPUBuffer* columnContextClipmapBuffer() const noexcept {
        return gpuResources_.columnContextClipmapBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* stackRecipesBuffer() const noexcept {
        return gpuResources_.stackRecipesBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* stratigraphyRecordsBuffer() const noexcept {
        return gpuResources_.stratigraphyRecordsBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* gridStateStorageBuffer() const noexcept {
        return gpuResources_.gridStateStorageBuffer;
    }

    [[nodiscard]] const terrain::sparseSdf::SparseSdfGridUniforms& activeGridUniforms() const noexcept {
        return activeGridUniforms_;
    }

    [[nodiscard]] const terrain::sparseSdf::ColumnContextClipmapState& columnContextClipmapState() const noexcept {
        return clipmapState_;
    }

    [[nodiscard]] const world::SurfaceFrameIdentity& activeFrameIdentity() const noexcept {
        return activeFrameIdentity_;
    }

    [[nodiscard]] bool frameIdentityChangedThisFrame() const noexcept {
        return frameIdentityChangedThisFrame_;
    }

    [[nodiscard]] std::uint32_t lastDirtyClipmapRingMask() const noexcept {
        return clipmapState_.lastDirtyRingMask;
    }

    [[nodiscard]] std::uint32_t lastMutatedSolidClipmapRingMask() const noexcept {
        return clipmapState_.lastMutatedSolidRingMask;
    }

    [[nodiscard]] std::uint32_t lastDirtyFluidClipmapRingMask() const noexcept {
        return clipmapState_.lastDirtyFluidRingMask;
    }

    [[nodiscard]] std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>
    latestCollisionField() const noexcept {
        return collisionBubbleController_.latestCollisionField();
    }

    [[nodiscard]] bool hasPendingCollisionReadback() const noexcept {
        return collisionBubbleController_.hasInFlightReadback();
    }

    [[nodiscard]] terrain::asyncReadback::AsyncGpuReadbackRingTelemetry collisionReadbackTelemetry() const noexcept {
        return collisionBubbleController_.readbackTelemetry();
    }

    [[nodiscard]] const terrain::sparseSdf::SparseSdfBrickPoolState& brickPoolState() const noexcept {
        return brickPoolState_;
    }

    [[nodiscard]] std::span<const terrain::sparseSdf::SparseSdfBrickBakeJob> lastBakedBrickJobs() const noexcept {
        return scratchBakeJobs_;
    }

    [[nodiscard]] std::uint64_t brickPoolGeneration() const noexcept {
        return brickPoolGeneration_;
    }

    [[nodiscard]] std::uint32_t activeBrickCount() const noexcept {
        return brickPoolState_.activeAllocatedSlotCount;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return gpuResources_.allocatedGpuBytes + collisionBubbleController_.allocatedGpuBytes();
    }

    [[nodiscard]] std::size_t lastUploadedBytes() const noexcept {
        return lastUploadedBytes_;
    }

    [[nodiscard]] double lastBakeEncodeMilliseconds() const noexcept {
        return lastBakeEncodeMilliseconds_;
    }

    [[nodiscard]] double lastRaymarchEncodeMilliseconds() const noexcept {
        return lastRaymarchEncodeMilliseconds_;
    }

    [[nodiscard]] std::uint32_t lastBakedBrickCount() const noexcept {
        return lastBakedBrickCount_;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    bool supported_ = false;
    bool activeForCurrentFrame_ = false;
    bool hasValidClipmapForCurrentFrame_ = false;
    bool frameIdentityChangedThisFrame_ = false;
    bool hasPendingGpuSubmission_ = false;
    bool hasCommittedGridUniforms_ = false;
    bool hasPendingGridUniformUpload_ = false;

    detail::SparseSdfGpuResourceBundle gpuResources_{};
    terrain::sparseSdf::ColumnContextClipmapState clipmapState_{};
    terrain::sparseSdf::SparseSdfBrickPoolState brickPoolState_{};
    terrain::sparseSdf::CollisionBubbleReadbackController collisionBubbleController_{};
    world::SurfaceFrameIdentity activeFrameIdentity_{};
    terrain::sparseSdf::SparseSdfGridUniforms activeGridUniforms_{};
    terrain::sparseSdf::SparseSdfGridUniforms committedGridUniforms_{};
    terrain::sparseSdf::SparseSdfGridUniforms stagedGridUniforms_{};

    std::vector<terrain::sparseSdf::DirtyClipmapBufferSpan> scratchDirtySpans_;
    std::array<std::uint32_t, terrain::meso_evolution::liveMesoClipmapDirtyBitmaskWordCount> scratchMesoDirtyBitmask_{};
    std::vector<terrain::sparseSdf::SparseSdfIndirectionUpdate> scratchIndirectionUpdates_;
    std::vector<terrain::sparseSdf::SparseSdfBrickBakeJob> scratchBakeJobs_;

    std::uint64_t frameCounter_ = 0U;
    std::uint64_t brickPoolGeneration_ = 0U;
    std::size_t lastUploadedBytes_ = 0U;
    std::uint32_t lastBakedBrickCount_ = 0U;
    double lastBakeEncodeMilliseconds_ = 0.0;
    double lastRaymarchEncodeMilliseconds_ = 0.0;
};

} // namespace sparseSdf
} // namespace derivean::render
