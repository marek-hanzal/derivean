#pragma once

#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"
#include "terrain-tile-manager/fn/TerrainTilePipelineSet.hpp"
#include "terrain-tile-manager/fn/TerrainTileTranslucentDispatch.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileFrameIdentity.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class OceanWaveFieldTextures;
class ScreenSpaceAmbientOcclusion;
class SurfaceDetailTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace terrainTileManager {

// Unified single-owner terrain tile manager owning Band A (VolumetricDualContouring), Band B (SurfaceMeshlet), and
// companion FluidChannel compilation, atomic solid+fluid GPU arena residency, zero-hole quadtree fallback swapping,
// depth/shadow passes, Pass-1 opaque draws, and Pass-2 translucent fluid refraction draws.
class TerrainTileManager final {
  public:
    TerrainTileManager() = default;
    ~TerrainTileManager();
    TerrainTileManager(const TerrainTileManager&) = delete;
    TerrainTileManager& operator=(const TerrainTileManager&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(
        SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> culledVisibleChunks,
        const engine::surfaceExplorer::SurfaceChunkStream& stream,
        const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
        double planetRadiusMeters, glm::dvec2 horizonRingCenterMeters, double horizonRingInnerHalfExtentMeters,
        bool horizonRingActive, const world::PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
        bool allowProgressiveStreaming, std::uint64_t landingGeneration, double uploadBudgetMilliseconds,
        double* recordedUploadMillisecondsOut = nullptr);

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const world::PlanetSurfaceUniforms& passUniforms,
                       world::SurfaceDepthPassMode depthPassMode) const noexcept;

    void drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                    const world::PlanetSurfaceUniforms& surfaceUniforms,
                    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                    const world::SurfaceLightingClipmap* surfaceClipmap,
                    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                    const world::SurfaceDetailTextures* surfaceDetailTextures,
                    const world::CascadeShadowRenderer* cascadeShadowRenderer,
                    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                    bool useLinearHdrPipeline) const noexcept;

    [[nodiscard]] bool drawTranslucentFluidPass(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget, SDL_GPUTextureFormat colorTargetFormat,
        SDL_GPUTexture* depthTarget, std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
        const world::SurfaceLightingClipmap& surfaceClipmap,
        const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
        const world::OceanWaveFieldTextures& oceanWaveFieldTextures,
        const world::AtmosphereLookupTextures& atmosphereLookupTextures,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
        bool useLinearHdrPipeline, const SDL_Rect* viewport) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool hasDrawableOpaqueTiles() const noexcept {
        const bool hasVolumetric = !drawBatches_.cameraVolumetricBatches.empty() &&
                                   gpuArenas_.volumetricArena.vertexStorageBuffer != nullptr &&
                                   gpuArenas_.volumetricArena.indexBuffer != nullptr;
        const bool hasMeshlet = !drawBatches_.meshletBatches.empty() &&
                                gpuArenas_.meshletArena.vertexStorageBuffer != nullptr &&
                                gpuArenas_.meshletArena.indexBuffer != nullptr &&
                                gpuArenas_.meshletArena.shellBlocksStorageBuffer != nullptr;
        const bool hasOpaqueFluid = !drawBatches_.opaqueFluidBatches.empty() &&
                                    gpuArenas_.opaqueFluidArena.vertexStorageBuffer != nullptr &&
                                    gpuArenas_.staticFluidIndexState.indexBuffer != nullptr;
        return hasVolumetric || hasMeshlet || hasOpaqueFluid;
    }

    [[nodiscard]] bool hasDrawableTranslucentFluidTiles() const noexcept {
        return !drawBatches_.translucentFluidBatches.empty() &&
               gpuArenas_.translucentFluidArena.vertexStorageBuffer != nullptr &&
               gpuArenas_.staticFluidIndexState.indexBuffer != nullptr;
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return remainingUnbuiltTileCount_ > 0U || hasPendingNearFieldStratifiedTiles_ || hasDeferredGpuUpload_;
    }

    [[nodiscard]] std::size_t activeTileCount() const noexcept { return drawBatches_.activeTileCount; }
    [[nodiscard]] std::size_t activeVolumetricTileCount() const noexcept { return drawBatches_.activeVolumetricTileCount; }
    [[nodiscard]] std::size_t activeMeshletTileCount() const noexcept { return drawBatches_.activeMeshletTileCount; }
    [[nodiscard]] std::size_t activeFluidTileCount() const noexcept { return drawBatches_.activeFluidTileCount; }
    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept { return gpuArenas_.lastUploadedBytes; }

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
    TerrainTileFrameIdentity activeFrameIdentity_{};
    TerrainTileRepresentationHistoryMap previousRepresentationByBounds_;
    TerrainTileCpuCacheMap tileCache_;
    TerrainTileGpuArenaState gpuArenas_{};
    TerrainTileDrawBatches drawBatches_{};

    std::vector<DesiredTerrainTile> desiredCameraTiles_;
    std::vector<DesiredTerrainTile> desiredShadowOnlyTiles_;
    std::vector<std::shared_ptr<const CompiledTerrainTile>> uploadCandidates_;
    TerrainTileKeySet hotTileKeys_;

    std::uint64_t frameCounter_ = 0U;
    std::size_t remainingUnbuiltTileCount_ = 0U;
    bool initialWarmupCompleted_ = false;
    bool hasPendingNearFieldStratifiedTiles_ = false;
    bool hasDeferredGpuUpload_ = false;
};

} // namespace terrainTileManager
} // namespace derivean::render
