#pragma once

#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "hdr-bloom/service/HdrBloomPostProcess.hpp"
#include "planet-surface/schema/PlanetSurfaceClockAndExposureState.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfaceGeometryState.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadState.hpp"
#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/PlanetWaterSurfaceRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCullingCache.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

struct SpaceSkyLayout;

class PlanetSurfaceRenderer {
  public:
    PlanetSurfaceRenderer() = default;
    ~PlanetSurfaceRenderer();
    PlanetSurfaceRenderer(const PlanetSurfaceRenderer&) = delete;
    PlanetSurfaceRenderer& operator=(const PlanetSurfaceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    // Shares the main-thread interactive WorkQueue with PlanetControl so surface rendering spawns zero duplicate pools.
    void setSharedWorkQueue(std::shared_ptr<core::WorkQueue> sharedWorkQueue) noexcept {
        sharedWorkQueue_ = std::move(sharedWorkQueue);
    }

    [[nodiscard]] bool draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                            const SpaceSkyTextures& skyTextures,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters,
                            float aspectRatio, const SpaceSkyLayout& skyLayout,
                            const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                            const PlanetSurfaceDrawOptions& options = {});
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::size_t visibleChunkCount() const noexcept { return geometryState_.visibleChunks.size(); }
    [[nodiscard]] std::size_t cachedStaticChunkCount() const noexcept { return geometryState_.staticChunks.size(); }
    [[nodiscard]] std::size_t totalCachedStaticChunkCount() const noexcept { return chunkCache_.totalCachedStaticChunkCount(); }
    [[nodiscard]] std::size_t dynamicFlowChunkCount() const noexcept { return geometryState_.resolvedDynamicEntries.size(); }

    [[nodiscard]] std::uint32_t heightfieldChunkCount() const noexcept {
        return staticBuffer_.drawCounts.heightfieldChunkCount + dynamicBuffer_.drawCounts.heightfieldChunkCount;
    }

    [[nodiscard]] std::size_t lastRemeshedStaticChunkCount() const noexcept {
        return geometryState_.lastRemeshedStaticChunkCount;
    }

    [[nodiscard]] std::size_t lastRemeshedDynamicChunkCount() const noexcept {
        return geometryState_.lastRemeshedDynamicChunkCount;
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return clockAndExposure_.lastUploadedGeometryBytes;
    }

    [[nodiscard]] double lastRemeshMilliseconds() const noexcept {
        return geometryState_.lastRemeshMilliseconds;
    }

    [[nodiscard]] double lastGpuEncodeMilliseconds() const noexcept {
        return clockAndExposure_.lastGpuEncodeMilliseconds;
    }
    [[nodiscard]] double lastGpuUploadMilliseconds() const noexcept {
        return clockAndExposure_.lastGpuUploadMilliseconds;
    }

    [[nodiscard]] double lastShadowPassEncodeMilliseconds() const noexcept {
        return cascadeShadowRenderer_.lastShadowPassEncodeMilliseconds();
    }

    [[nodiscard]] double lastDepthPrepassEncodeMilliseconds() const noexcept {
        return cascadeShadowRenderer_.lastDepthPrepassEncodeMilliseconds();
    }

    [[nodiscard]] double lastScreenSpaceOcclusionEncodeMilliseconds() const noexcept {
        return screenSpaceOcclusion_.lastEncodeMilliseconds();
    }

    [[nodiscard]] bool lastShadowCascadesActive() const noexcept {
        return cascadeShadowRenderer_.lastShadowCascadesActive();
    }

    [[nodiscard]] const ScreenSpaceAmbientOcclusion& screenSpaceAmbientOcclusion() const noexcept {
        return screenSpaceOcclusion_;
    }

    [[nodiscard]] const VolumetricTerrainRenderer& volumetricTerrainRenderer() const noexcept {
        return volumetricTerrainRenderer_;
    }

    [[nodiscard]] const BreaklineMeshletRenderer& breaklineMeshletRenderer() const noexcept {
        return breaklineMeshletRenderer_;
    }

    [[nodiscard]] const HorizonEnvelopeRenderer& horizonEnvelopeRenderer() const noexcept {
        return horizonEnvelopeRenderer_;
    }

    [[nodiscard]] std::size_t volumetricVisibleBrickCount() const noexcept {
        return volumetricTerrainRenderer_.visibleBrickCount();
    }

    [[nodiscard]] std::size_t volumetricUploadedTriangleCount() const noexcept {
        return volumetricTerrainRenderer_.uploadedTriangleCount();
    }

    [[nodiscard]] std::size_t volumetricCoveredStaticChunkCount() const noexcept {
        return volumetricTerrainRenderer_.coveredStaticChunkCount();
    }

    [[nodiscard]] double lastClipmapUpdateMilliseconds() const noexcept {
        return surfaceClipmap_.lastUpdateMilliseconds();
    }

    [[nodiscard]] std::size_t lastClipmapUpdatedTexelCount() const noexcept {
        return surfaceClipmap_.lastUpdatedTexelCount();
    }

    [[nodiscard]] float lastCameraExposureScale() const noexcept {
        return clockAndExposure_.lastCameraExposureScale;
    }

    [[nodiscard]] float lastTargetCameraExposureScale() const noexcept {
        return clockAndExposure_.lastTargetCameraExposureScale;
    }

    [[nodiscard]] HdrBloomPostProcess& hdrBloomPostProcess() noexcept {
        return hdrBloom_;
    }

    void setSurfaceLandingGeneration(std::uint64_t landingGeneration) noexcept {
        clockAndExposure_.currentLandingGeneration = landingGeneration;
        chunkCache_.setLandingGeneration(landingGeneration);
    }

    [[nodiscard]] bool matchesCommittedLandingGeneration(std::uint64_t landingGeneration) const noexcept {
        return chunkCache_.matchesCommittedLandingGeneration(landingGeneration);
    }

    [[nodiscard]] bool hasPendingProgressiveChunks() const noexcept {
        return chunkCache_.hasPendingProgressiveChunks() || surfaceClipmap_.hasPendingStaggeredReset() ||
               volumetricTerrainRenderer_.hasPendingProgressiveBricks() ||
               breaklineMeshletRenderer_.hasPendingProgressiveTiles() || horizonEnvelopeRenderer_.hasPendingBuild();
    }

    [[nodiscard]] std::size_t activeStaticTransitionCount() const noexcept {
        return chunkCache_.activeTransitionCount();
    }

    [[nodiscard]] std::size_t staticArenaResidentSlotCount() const noexcept {
        return staticBuffer_.arenaState.residentSlots.size();
    }

    [[nodiscard]] std::uint64_t staticArenaTotalAllocatedSlotCount() const noexcept {
        return staticBuffer_.arenaState.totalAllocatedSlotCount;
    }

    [[nodiscard]] std::uint64_t staticArenaTotalFullRebuildCount() const noexcept {
        return staticBuffer_.arenaState.totalFullRebuildCount;
    }

    [[nodiscard]] std::uint64_t staticArenaEmergencyReclamationCount() const noexcept {
        return staticBuffer_.arenaState.emergencyReclamationCount;
    }

    [[nodiscard]] std::size_t lastStaticFallbackAncestorCount() const noexcept {
        return chunkCache_.lastStaticFallbackAncestors().size();
    }

  private:
    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUGraphicsPipeline* surfacePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrSurfacePipeline_ = nullptr;
    PlanetSurfaceSkyRenderer skyRenderer_{};
    SDL_GPUBuffer* indices_ = nullptr;
    HdrBloomPostProcess hdrBloom_{};
    CascadeShadowRenderer cascadeShadowRenderer_{};
    ScreenSpaceAmbientOcclusion screenSpaceOcclusion_{};
    VolumetricTerrainRenderer volumetricTerrainRenderer_{};
    BreaklineMeshletRenderer breaklineMeshletRenderer_{};
    HorizonEnvelopeRenderer horizonEnvelopeRenderer_{};
    DynamicSurfaceVoxelRenderer dynamicVoxelRenderer_{};
    VolumetricPlumeRenderer volumetricPlumeRenderer_{};
    VolumetricCloudNoiseTextures volumetricCloudNoise_{};
    OceanWaveFieldTextures oceanWaveFieldTextures_{};
    AtmosphereLookupTextures atmosphereLookupTextures_{};
    SurfaceDetailTextures surfaceDetailTextures_{};
    PlanetWaterSurfaceRenderer waterSurfaceRenderer_{};
    SurfaceGeometryGpuBuffer staticBuffer_{};
    SurfaceGeometryGpuBuffer dynamicBuffer_{};
    std::shared_ptr<core::WorkQueue> sharedWorkQueue_;
    std::unique_ptr<core::WorkQueue> workQueue_;
    SurfaceChunkCullingCache cullingCache_{};
    SurfaceChunkGeometryCache chunkCache_{};
    SurfaceLightingClipmap surfaceClipmap_{};
    PlanetSurfaceUploadState uploadState_{};
    PlanetSurfaceGeometryState geometryState_{};
    PlanetSurfaceClockAndExposureState clockAndExposure_{};
};

} // namespace world
} // namespace derivean::render
