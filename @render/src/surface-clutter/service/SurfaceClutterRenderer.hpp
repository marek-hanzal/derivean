#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterDrawBatch.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-clutter/service/SurfaceClutterTileCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// GPU-instanced renderer for physically grounded geological surface clutter (boulders, talus blocks, river cobbles,
// cliff slabs, and rooted pebble clusters), bucketing all resident instances into <= 48 instanced draw calls with
// zero GPU re-upload on camera rotations and small walks.
class SurfaceClutterRenderer final {
  public:
    SurfaceClutterRenderer() = default;
    ~SurfaceClutterRenderer();
    SurfaceClutterRenderer(const SurfaceClutterRenderer&) = delete;
    SurfaceClutterRenderer& operator=(const SurfaceClutterRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void clearActiveDraws(bool resetPendingProgressive = true) noexcept;

    [[nodiscard]] bool prepareAndUpload(SDL_GPUCommandBuffer* commands,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                        const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
                                        const engine::surfaceExplorer::SurfaceRelief* relief,
                                        core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                        std::size_t& uploadedGeometryBytesOut);

    void draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands, const PlanetSurfaceUniforms& uniforms,
              bool useLinearHdrPipeline) const noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::size_t visibleTileCount() const noexcept {
        return visibleTileCount_;
    }

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

    [[nodiscard]] std::size_t drawBatchCount() const noexcept {
        return activeDrawBatches_.size();
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return pendingProgressiveTileCount_ != 0U;
    }

    [[nodiscard]] std::size_t residentCachedTileCount() const noexcept {
        return tileCache_.residentTileCount();
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrPipeline_ = nullptr;
    SDL_GPUBuffer* atlasVertexBuffer_ = nullptr;
    SDL_GPUBuffer* atlasIndexBuffer_ = nullptr;
    SDL_GPUBuffer* instanceStorageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* instanceTransferBuffer_ = nullptr;
    std::uint32_t instanceCapacityBytes_ = 0U;

    engine::surfaceClutter::SurfaceClutterTileCache tileCache_{
        engine::surfaceClutter::surfaceClutterCacheMaximumResidentTiles};
    std::vector<engine::surfaceClutter::SurfaceClutterTileKey> requestedTileKeys_;
    std::vector<SurfaceClutterDrawBatch> activeDrawBatches_;
    std::vector<std::shared_ptr<const engine::surfaceClutter::SurfaceClutterTileData>> committedUploadedTiles_;
    std::vector<std::shared_ptr<const engine::surfaceClutter::SurfaceClutterTileData>> pendingUploadedTiles_;
    glm::i64vec2 committedLevelOfDetailBucket_{0, 0};
    glm::i64vec2 pendingLevelOfDetailBucket_{0, 0};
    std::uint64_t cachedPlanetRevision_ = 0U;
    glm::dvec3 cachedChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 cachedChartEast_{1.0, 0.0, 0.0};
    double cachedRadiusMeters_ = 0.0;
    bool hasCachedFrameIdentity_ = false;
    std::size_t visibleTileCount_ = 0U;
    std::uint32_t uploadedInstanceCount_ = 0U;
    std::size_t pendingProgressiveTileCount_ = 0U;
    bool hasCommittedGpuUpload_ = false;
    bool hasPendingGpuUpload_ = false;
    bool hasPendingAtlasUpload_ = false;
};

} // namespace world
} // namespace derivean::render
