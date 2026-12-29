#pragma once

#include "archetype-fluid/fn/ArchetypeFluidTileCacheOperations.hpp"
#include "archetype-fluid/fn/ExcludedArchetypeFluidBoundsIndex.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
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
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace archetypeFluid {
namespace detail {
struct FluidFallbackSamplersAndTextures;
} // namespace detail

// Per-tile FluidChannel GPU renderer owning Pass 1 opaque fluid surfaces (molten silicate crust and consolidated sea
// ice) and Pass 2 translucent refracting liquid fluid surfaces strictly from simulation-driven archetype tiles.
class TileFluidRenderer final {
  public:
    TileFluidRenderer() = default;
    ~TileFluidRenderer();
    TileFluidRenderer(const TileFluidRenderer&) = delete;
    TileFluidRenderer& operator=(const TileFluidRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(
        SDL_GPUCommandBuffer* commandBuffer, std::span<const engine::surfaceExplorer::SurfaceChunk> visibleChunks,
        const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
        double radiusMeters, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
        std::uint64_t landingGeneration, double uploadBudgetMilliseconds,
        std::span<const glm::ivec3> excludedAllOpaqueTileBounds = {},
        std::span<const glm::ivec3> excludedOpaqueMoltenTileBounds = {},
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot* precomputedWaveFieldSnapshot = nullptr);

    [[nodiscard]] bool hasDrawableOpaqueFluidTiles() const noexcept {
        return !activeOpaqueDrawBatches_.empty() && opaqueArena_.vertexStorageBuffer != nullptr &&
               staticIndexState_.indexBuffer != nullptr;
    }

    [[nodiscard]] bool hasDrawableTranslucentFluidTiles() const noexcept {
        return !activeTranslucentDrawBatches_.empty() && translucentArena_.vertexStorageBuffer != nullptr &&
               staticIndexState_.indexBuffer != nullptr;
    }

    void drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                    const world::PlanetSurfaceUniforms& surfaceUniforms,
                    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                    const world::SurfaceLightingClipmap* surfaceClipmap,
                    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                    const world::CascadeShadowRenderer* cascadeShadowRenderer,
                    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                    bool useLinearHdrPipeline) const noexcept;

    [[nodiscard]] bool drawTranslucentPass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                           SDL_GPUTextureFormat colorTargetFormat, SDL_GPUTexture* depthTarget,
                                           std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
                                           const world::SurfaceLightingClipmap& surfaceClipmap,
                                           const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                           const world::OceanWaveFieldTextures& oceanWaveFieldTextures,
                                           const world::AtmosphereLookupTextures& atmosphereLookupTextures,
                                           const world::PlanetSurfaceUniforms& surfaceUniforms,
                                           const engine::surfaceExplorer::SurfaceExplorerView& explorerView,
                                           float nearPlaneMeters, float farPlaneMeters, bool useLinearHdrPipeline,
                                           const SDL_Rect* viewport) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return lastUploadedGeometryBytes_;
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return remainingUnbuiltTileCount_ > 0U || deferredGpuUploadPending_;
    }

    [[nodiscard]] std::size_t visibleFluidTileCount() const noexcept {
        return activeOpaqueDrawBatches_.size() + activeTranslucentDrawBatches_.size();
    }

  private:
    void releaseOpaqueSceneCopyTextures() noexcept;
    [[nodiscard]] detail::FluidFallbackSamplersAndTextures fallbackSamplersAndTextures() const noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUGraphicsPipeline* opaqueHdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* opaqueSdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* translucentHdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* translucentSdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* downsampleHdrPipeline_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTexture* fallbackColorTexture2d_ = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d_ = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray_ = nullptr;
    SDL_GPUTexture* fallbackTexture3d_ = nullptr;
    bool fallbackTexturesInitialized_ = false;
    bool hasPendingFallbackInitialization_ = false;
    SDL_GPUTexture* opaqueSceneCopyTexture_ = nullptr;
    SDL_GPUTexture* opaqueDepthCopyTexture_ = nullptr;
    SDL_GPUTextureFormat copyColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t copyWidthPixels_ = 0U;
    std::uint32_t copyHeightPixels_ = 0U;

    ArchetypeFluidVertexWaveTextures vertexWaveTextures_{};
    TileFluidStaticIndexState staticIndexState_{};
    ArchetypeFluidFrameIdentity activeFrameIdentity_{};
    detail::ArchetypeFluidTileCacheMap tileCache_;
    TileFluidGpuArenaState opaqueArena_{};
    TileFluidGpuArenaState translucentArena_{};
    std::vector<detail::RequestedFluidChunkEntry> requestedChunks_;
    std::vector<ArchetypeFluidTileKey> missingKeys_;
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>> activeOpaqueTiles_;
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>> activeTranslucentTiles_;
    std::vector<TileFluidDrawBatch> activeOpaqueDrawBatches_;
    std::vector<TileFluidDrawBatch> activeTranslucentDrawBatches_;
    detail::ExcludedArchetypeFluidBoundsIndex excludedOpaqueBoundsIndex_{};
    std::uint64_t frameCounter_ = 0U;
    std::size_t remainingUnbuiltTileCount_ = 0U;
    std::size_t lastUploadedGeometryBytes_ = 0U;
    bool initialWarmupCompleted_ = false;
    bool deferredGpuUploadPending_ = false;
};

} // namespace archetypeFluid
} // namespace derivean::render
