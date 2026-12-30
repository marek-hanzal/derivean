#pragma once

#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-tile-manager/fn/PlanCdlodTerrainQuadtree.hpp"
#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"
#include "terrain-tile-manager/fn/TerrainTileDrawDispatch.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"
#include "terrain-tile-manager/fn/TerrainTilePipelineSet.hpp"
#include "terrain-tile-manager/fn/TerrainTileTranslucentDispatch.hpp"
#include "terrain-tile-manager/fn/TerrainTileVisibilityDrawDispatch.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileFrameIdentity.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace terrainTileManager {

// Single unified owner of planetary surface terrain rendering from 0 m to the 524+ km horizon via a non-overlapping
// 64x64 CDLOD geomorphing quadtree with near-field 3D Dual Contouring overhangs, companion FluidChannel rendering,
// hardware-instanced micro-clutter, and Unified Visibility Buffer Pass A submission.
class TerrainTileManager final {
  public:
    TerrainTileManager() = default;
    ~TerrainTileManager();
    TerrainTileManager(const TerrainTileManager&) = delete;
    TerrainTileManager& operator=(const TerrainTileManager&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(
        SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
        const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot* oceanWaveFieldSnapshot,
        core::WorkQueue* workQueue, bool allowProgressiveStreaming, std::uint64_t landingGeneration,
        double uploadBudgetMilliseconds, double* recordedUploadMillisecondsOut = nullptr);

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const world::PlanetSurfaceUniforms& passUniforms,
                       world::SurfaceDepthPassMode depthPassMode) const noexcept;

    void collectVisibilityDraws(std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
                                visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                TerrainTileVisibilityDrawOffsets& drawOffsetsOut) const;

    void drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                        const world::PlanetSurfaceUniforms& surfaceUniforms,
                        const visibilityBuffer::VisibilityBufferPipelineSet& visibilityPipelines,
                        const TerrainTileVisibilityDrawOffsets& drawOffsets) const noexcept;

    [[nodiscard]] bool drawTranslucentFluidPass(const TerrainTileTranslucentPassInputs& passInputs) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool allCameraTerrainFitsInsideDistanceSquared(const glm::vec3& eyeMeters,
                                                                 float maximumDistanceSquared) const noexcept {
        return detail::allCameraTerrainBatchesFitInsideDistanceSquared(drawBatches_, eyeMeters, maximumDistanceSquared);
    }

    [[nodiscard]] bool hasDrawableOpaqueFluidTiles() const noexcept {
        return !drawBatches_.opaqueFluidBatches.empty() && gpuArenas_.opaqueFluidArena.vertexStorageBuffer != nullptr &&
               gpuArenas_.staticFluidIndexState.indexBuffer != nullptr;
    }

    [[nodiscard]] bool hasDrawableDepthSolidTiles() const noexcept {
        const bool hasCdlod = !drawBatches_.cameraCdlodBatches.empty() &&
                              gpuArenas_.cdlodArena.vertexStorageBuffer != nullptr &&
                              gpuArenas_.staticCdlodIndexState.indexBuffer != nullptr;
        const bool hasVolumetric = !drawBatches_.cameraVolumetricBatches.empty() &&
                                   gpuArenas_.volumetricArena.vertexStorageBuffer != nullptr &&
                                   gpuArenas_.volumetricArena.indexBuffer != nullptr;
        return hasCdlod || hasVolumetric || archetypeInstanceRenderer_.hasCameraSolidInstances();
    }

    [[nodiscard]] bool hasShadowCastingTiles() const noexcept {
        return !drawBatches_.shadowCdlodBatches.empty() || !drawBatches_.shadowVolumetricBatches.empty() ||
               archetypeInstanceRenderer_.hasShadowCastingInstances();
    }

    [[nodiscard]] bool hasDrawableOpaqueTiles() const noexcept {
        return hasDrawableDepthSolidTiles() || hasDrawableOpaqueFluidTiles() ||
               archetypeInstanceRenderer_.hasCameraAnyInstances();
    }

    [[nodiscard]] bool hasDrawableTranslucentFluidTiles() const noexcept {
        return !drawBatches_.translucentFluidBatches.empty() &&
               gpuArenas_.translucentFluidArena.vertexStorageBuffer != nullptr &&
               gpuArenas_.staticFluidIndexState.indexBuffer != nullptr;
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return remainingUnbuiltTileCount_ > 0U || hasPendingNearFieldStratifiedTiles_ || hasDeferredGpuUpload_;
    }

    [[nodiscard]] std::size_t activeTileCount() const noexcept {
        return drawBatches_.activeTileCount;
    }

    [[nodiscard]] std::size_t activeCdlodTileCount() const noexcept {
        return drawBatches_.activeCdlodTileCount;
    }

    [[nodiscard]] std::size_t activeVolumetricTileCount() const noexcept {
        return drawBatches_.activeVolumetricTileCount;
    }

    [[nodiscard]] std::size_t activeFluidTileCount() const noexcept {
        return drawBatches_.activeFluidTileCount;
    }

    [[nodiscard]] std::size_t activeTriangleCount() const noexcept {
        return drawBatches_.activeTriangleCount;
    }

    [[nodiscard]] std::size_t activeDrawCallCount() const noexcept {
        return drawBatches_.activeDrawCallCount;
    }

    [[nodiscard]] std::size_t residentGpuTileCount() const noexcept {
        return gpuArenas_.residentTiles.size();
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return gpuArenas_.lastUploadedBytes + archetypeInstanceRenderer_.lastUploadedBytes();
    }

    [[nodiscard]] double lastTileBakeMilliseconds() const noexcept {
        return lastTileBakeMilliseconds_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return computeAllocatedTerrainTileGpuBytes(gpuArenas_) + archetypeInstanceRenderer_.allocatedGpuBytes();
    }

    [[nodiscard]] const archetypeInstances::ArchetypeInstanceRenderer& archetypeInstanceRenderer() const noexcept {
        return archetypeInstanceRenderer_;
    }

    [[nodiscard]] std::size_t activeArchetypeInstanceCount() const noexcept {
        return archetypeInstanceRenderer_.cameraVisibleInstanceCount();
    }

  private:
    void synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                  const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                  std::uint64_t landingGeneration);

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    detail::TerrainTilePipelineAndFallbackState pipelines_{};
    detail::TerrainTileOpaqueSceneCopyState sceneCopyState_{};
    archetypeFluid::ArchetypeFluidVertexWaveTextures vertexWaveTextures_{};
    archetypeInstances::ArchetypeInstanceRenderer archetypeInstanceRenderer_{};
    TerrainTileFrameIdentity activeFrameIdentity_{};
    CdlodQuadtreeHysteresisState quadtreeHysteresisState_{};
    TerrainTileCpuCacheMap tileCache_;
    TerrainTileGpuArenaState gpuArenas_{};
    TerrainTileDrawBatches drawBatches_{};

    std::vector<DesiredTerrainTile> desiredCameraTiles_;
    std::vector<DesiredTerrainTile> desiredShadowOnlyTiles_;
    std::vector<std::shared_ptr<const CompiledTerrainTile>> uploadCandidates_;
    TerrainTileBoundsSet hotBounds_;

    std::uint64_t frameCounter_ = 0U;
    std::size_t remainingUnbuiltTileCount_ = 0U;
    double lastTileBakeMilliseconds_ = 0.0;
    bool initialWarmupCompleted_ = false;
    bool hasPendingNearFieldStratifiedTiles_ = false;
    bool hasDeferredGpuUpload_ = false;
};

} // namespace terrainTileManager
} // namespace derivean::render
