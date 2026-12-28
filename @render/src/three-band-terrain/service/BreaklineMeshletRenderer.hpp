#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/fn/BreaklineMeshletGpuDispatch.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class ScreenSpaceAmbientOcclusion;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;

// Owns Band B (3..65.5 km) Garland & Heckbert QEM breakline-aligned adaptive meshlet compilation on core::WorkQueue,
// GPU storage/index + CompiledStratigraphicShellBlock uploads, atomic static-heightfield roof suppression, depth-only
// passes, and Policarpo et al. (2005) Slang stratigraphic shell raymarching opaque draws.
class BreaklineMeshletRenderer {
  public:
    BreaklineMeshletRenderer() = default;
    ~BreaklineMeshletRenderer();
    BreaklineMeshletRenderer(const BreaklineMeshletRenderer&) = delete;
    BreaklineMeshletRenderer& operator=(const BreaklineMeshletRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(SDL_GPUCommandBuffer* commandBuffer,
                                             std::span<const glm::vec4> candidateStaticChunks,
                                             std::span<const SurfaceChunkCacheKey> staticFallbackAncestors,
                                             const CoveredThreeBandStaticChunkSet& excludedLowerBandKeys,
                                             const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
                                             glm::dvec2 horizonRingCenterMeters, bool horizonRingActive,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             const engine::surfaceExplorer::SurfaceRelief* relief,
                                             double planetRadiusMeters, core::WorkQueue* workQueue,
                                             bool allowProgressiveStreaming, std::uint64_t landingGeneration);

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const PlanetSurfaceUniforms& passUniforms, SurfaceDepthPassMode depthPassMode) const noexcept;

    void drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                    const PlanetSurfaceUniforms& surfaceUniforms,
                    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                    const CascadeShadowShaderUniforms& cascadeShadowUniforms,
                    const SurfaceLightingClipmap* surfaceClipmap,
                    const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                    const AtmosphereLookupTextures* atmosphereLookupTextures,
                    const CascadeShadowRenderer* cascadeShadowRenderer,
                    const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion, bool useLinearHdrPipeline) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] const CoveredThreeBandStaticChunkSet& coveredStaticChunkKeys() const noexcept {
        return coveredStaticChunkKeys_;
    }

    [[nodiscard]] bool hasDrawableMeshlets() const noexcept {
        return !activeDrawBatches_.empty();
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        return remainingUnbuiltTileCount_ > 0U;
    }

    [[nodiscard]] std::size_t visibleMeshletCount() const noexcept {
        return activeDrawBatches_.size();
    }

    [[nodiscard]] std::size_t uploadedTriangleCount() const noexcept {
        return activeTriangleCount_;
    }

    [[nodiscard]] std::size_t activeShellBlockCount() const noexcept {
        return activeShellBlockCount_;
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return lastUploadedGeometryBytes_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return static_cast<std::size_t>(vertexCapacityBytes_) + static_cast<std::size_t>(indexCapacityBytes_) +
               static_cast<std::size_t>(shellBlockCapacityBytes_);
    }

  private:
    void synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                  const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                  double planetRadiusMeters, std::uint64_t landingGeneration);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrOpaquePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrOpaquePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassDepthPipeline_ = nullptr;
    SDL_GPUBuffer* vertexStorageBuffer_ = nullptr;
    SDL_GPUBuffer* indexBuffer_ = nullptr;
    SDL_GPUBuffer* shellBlocksStorageBuffer_ = nullptr;
    std::uint32_t vertexCapacityBytes_ = 0U;
    std::uint32_t indexCapacityBytes_ = 0U;
    std::uint32_t shellBlockCapacityBytes_ = 0U;
    ThreeBandFrameIdentity activeFrameIdentity_{};
    detail::BandBMeshletTileCacheMap tileCache_;
    std::vector<PlannedBandBMeshletChunk> plannedChunks_;
    std::vector<BandBMeshletTileKey> lastUploadedKeySequence_;
    std::vector<BandBMeshletTileKey> pendingUploadedKeySequence_;
    bool hasPendingUpload_ = false;
    bool initialWarmupCompleted_ = false;
    std::uint64_t frameCounter_ = 0U;
    std::size_t remainingUnbuiltTileCount_ = 0U;
    std::size_t activeTriangleCount_ = 0U;
    std::size_t activeShellBlockCount_ = 0U;
    std::size_t lastUploadedGeometryBytes_ = 0U;
    CoveredThreeBandStaticChunkSet coveredStaticChunkKeys_;
    std::vector<detail::BreaklineMeshletDrawBatch> activeDrawBatches_;
    std::vector<BreaklineMeshletGpuVertex> stagedVertices_;
    std::vector<std::uint16_t> stagedIndices_;
    std::vector<engine::breaklineMeshlets::CompiledStratigraphicShellBlock> stagedShellBlocks_;
};

} // namespace world
} // namespace derivean::render
