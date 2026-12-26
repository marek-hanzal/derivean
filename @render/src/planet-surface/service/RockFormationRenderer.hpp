#pragma once

#include "planet-surface/fn/RockFormationGpuBufferHelpers.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/RockFormationTileDrawBatch.hpp"
#include "planet-surface/schema/RockFormationTileScreenCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/schema/RockFormationTileKey.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"
#include "surface-rock-formations/service/RockFormationMeshCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// GPU renderer for sparse authoritative 3D dual-contoured rock-formation tiles (sandstone rock cities, humid karst
// towers, and coastal sea arches), shading directly through PlanetSurface.frag with zero cost outside active provinces.
class RockFormationRenderer final {
  public:
    static constexpr std::size_t maximumResidentCachedTiles = 1536U;

    RockFormationRenderer() = default;
    ~RockFormationRenderer();
    RockFormationRenderer(const RockFormationRenderer&) = delete;
    RockFormationRenderer& operator=(const RockFormationRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUpload(SDL_GPUCommandBuffer* commands,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                        const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
                                        float aspectRatio, const engine::surfaceExplorer::SurfaceRelief* relief,
                                        core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                        std::size_t& uploadedGeometryBytesOut);

    void draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands, const PlanetSurfaceUniforms& uniforms,
              bool useLinearHdrPipeline) const noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::size_t visibleTileCount() const noexcept {
        return visibleTileCount_;
    }

    [[nodiscard]] std::size_t drawBatchCount() const noexcept {
        return activeDrawBatches_.size();
    }

    [[nodiscard]] std::uint32_t uploadedTriangleCount() const noexcept {
        return uploadedTriangleCount_;
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return pendingProgressiveTileCount_ != 0U;
    }

    [[nodiscard]] std::size_t residentCachedTileCount() const noexcept {
        return meshCache_.residentTileCount();
    }

  private:
    void clearActiveDraws(bool resetPendingProgressive = true) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrPipeline_ = nullptr;
    SDL_GPUBuffer* vertexStorageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* vertexTransferBuffer_ = nullptr;
    std::uint32_t vertexCapacityBytes_ = 0U;
    SDL_GPUBuffer* indexBuffer_ = nullptr;
    SDL_GPUTransferBuffer* indexTransferBuffer_ = nullptr;
    std::uint32_t indexCapacityBytes_ = 0U;

    engine::surfaceRockFormations::RockFormationMeshCache meshCache_{maximumResidentCachedTiles};
    RockFormationTileScreenCache tileScreenCache_{};
    std::vector<engine::surfaceRockFormations::RockFormationTileKey> requestedTileKeys_;
    std::vector<RockFormationUploadedTileBatch> uploadedTileBatches_;
    std::vector<RockFormationTileDrawBatch> activeDrawBatches_;
    std::vector<std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>> committedUploadedMeshes_;
    std::vector<std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>> pendingUploadedMeshes_;
    std::uint64_t cachedPlanetRevision_ = 0U;
    glm::dvec3 cachedChartUp_{};
    glm::dvec3 cachedChartEast_{};
    double cachedRadiusMeters_ = 0.0;
    bool hasCachedFrameIdentity_ = false;
    std::size_t visibleTileCount_ = 0U;
    std::uint32_t uploadedTriangleCount_ = 0U;
    std::size_t pendingProgressiveTileCount_ = 0U;
    bool hasCommittedGpuUpload_ = false;
    bool hasPendingGpuUpload_ = false;
    bool useSixteenBitIndices_ = true;
};

} // namespace world
} // namespace derivean::render
