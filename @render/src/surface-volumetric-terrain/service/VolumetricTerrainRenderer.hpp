#pragma once

#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "planet-surface/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class ScreenSpaceAmbientOcclusion;
class SurfaceDetailTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;

using CoveredVolumetricStaticChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Owns sparse 16^3 3D volumetric terrain brick streaming, compact 32-byte GPU vertex/index arena uploads, atomic
// zero-hole Pass-1 heightfield coverage tracking, 3-cascade shadow depth casting, reversed-Z CameraDepthPrepass draws
// feeding half-resolution compute GTAO, and LOADOP_CLEAR + depthWrite + GREATER Pass-1 shaded brick draws.
class VolumetricTerrainRenderer {
  public:
    VolumetricTerrainRenderer() = default;
    ~VolumetricTerrainRenderer();
    VolumetricTerrainRenderer(const VolumetricTerrainRenderer&) = delete;
    VolumetricTerrainRenderer& operator=(const VolumetricTerrainRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(SDL_GPUCommandBuffer* commandBuffer,
                                             std::span<const glm::vec4> candidateBandAChunks,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             const engine::surfaceExplorer::SurfaceRelief* relief,
                                             double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms,
                                             core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                             std::uint64_t landingGeneration,
                                             double gpuUploadBudgetMilliseconds = -1.0,
                                             double* recordedUploadMillisecondsOut = nullptr,
                                             const CoveredVolumetricStaticChunkSet* cameraOwnedKeys = nullptr,
                                             const CoveredVolumetricStaticChunkSet* nonCameraBandOwnedKeys = nullptr);

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const PlanetSurfaceUniforms& passUniforms, SurfaceDepthPassMode depthPassMode) const noexcept;

    void drawOpaque(
        SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
        const PlanetSurfaceUniforms& surfaceUniforms, const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
        const MagmaCrustShaderUniforms& magmaCrustUniforms, const CascadeShadowShaderUniforms& cascadeShadowUniforms,
        const SurfaceLightingClipmap* surfaceClipmap, const VolumetricCloudNoiseTextures* volumetricCloudNoise,
        const AtmosphereLookupTextures* atmosphereLookupTextures, const SurfaceDetailTextures* surfaceDetailTextures,
        const CascadeShadowRenderer* cascadeShadowRenderer, const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
        bool useLinearHdrPipeline) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] const CoveredVolumetricStaticChunkSet& coveredStaticChunkKeys() const noexcept {
        return coveredStaticChunkKeys_;
    }

    [[nodiscard]] bool hasDrawableBricks() const noexcept {
        return !activeCameraDrawableBricks_.empty();
    }

    [[nodiscard]] bool hasShadowCastingBricks() const noexcept {
        return !activeCoveredBrickSlots_.empty();
    }

    [[nodiscard]] bool hasPendingProgressiveBricks() const noexcept {
        return remainingUnbuiltBrickCount_ > 0U || hasPendingNearFieldStratifiedTiles_ || hasPendingGpuUpload_;
    }

    [[nodiscard]] std::size_t visibleBrickCount() const noexcept {
        return activeCameraDrawableBricks_.size();
    }

    [[nodiscard]] std::size_t residentGpuBrickCount() const noexcept {
        return gpuArena_.residentBricks.size();
    }

    [[nodiscard]] std::size_t uploadedTriangleCount() const noexcept {
        return activeUploadedTriangleCount_;
    }

    [[nodiscard]] std::size_t coveredStaticChunkCount() const noexcept {
        return coveredStaticChunkKeys_.size();
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return gpuArena_.lastUploadedBytes;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept;

  private:
    struct ActiveFrameSignature {
        engine::surfaceVolumetricTerrain::VolumetricTerrainCacheRevision revision{};
        std::uint64_t planetSeed = 0U;
        std::uint64_t sourceRunIdentity = 0U;
        std::uint64_t landingGeneration = 0U;
        glm::dvec3 chartUp{0.0};
        glm::dvec3 chartEast{0.0};
        double planetRadiusMeters = 0.0;
        bool initialized = false;

        [[nodiscard]] bool operator==(const ActiveFrameSignature&) const noexcept = default;
    };

    void synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                  const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                  std::uint64_t landingGeneration);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrDepthWritePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrDepthWritePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassDepthPipeline_ = nullptr;
    engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache brickCache_{volumetricCpuCacheMaximumResidentBricks};
    VolumetricTerrainGpuArenaState gpuArena_{};
    VolumetricChunkPlanCacheMap chunkPlanCache_{};
    ActiveFrameSignature activeFrameSignature_{};
    std::uint64_t frameCounter_ = 0U;
    std::uint64_t chartReanchorEpoch_ = 0U;
    bool initialWarmupCompleted_ = false;
    bool hasPendingNearFieldStratifiedTiles_ = false;
    bool hasPendingGpuUpload_ = false;
    std::size_t remainingUnbuiltBrickCount_ = 0U;
    std::size_t activeUploadedTriangleCount_ = 0U;
    std::vector<PlannedVolumetricStaticChunk> plannedStaticChunks_;
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> requestedBrickKeys_;
    CoveredVolumetricStaticChunkSet coveredStaticChunkKeys_;
    std::vector<VolumetricTerrainGpuBrickSlot> activeCoveredBrickSlots_;
    std::vector<VolumetricTerrainGpuBrickSlot> activeCameraDrawableBricks_;
};

} // namespace world
} // namespace derivean::render
