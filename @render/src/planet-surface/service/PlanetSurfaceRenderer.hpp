#pragma once

#include "hdr-bloom/service/HdrBloomPostProcess.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "planet-surface/schema/SurfaceUploadedChunkSignature.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/PlanetWaterSurfaceRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCullingCache.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

struct SpaceSkyLayout;

struct PlanetSurfaceDrawOptions {
    bool daylightEnabled = true;
    bool waterRenderingVisible = true;
    bool allowProgressiveChunkStreaming = false;
    bool allowStaggeredClipmapReset = true;
    SurfaceFlashlightMode flashlightMode = SurfaceFlashlightMode::Off;
    float surfaceAtmosphericPressureScale = 0.0f;
    float atmosphericScaleHeightMeters = 8400.0f;
    AtmosphericOpticalUniforms atmosphericOptics{};
    std::optional<SDL_Rect> viewport{};
    // Optional explicit frame delta [seconds] for base-2 logarithmic temporal eye adaptation:
    // negative uses measured wall-clock frame intervals, zero snaps directly to target exposure,
    // and positive applies deterministic exponential adaptation for that exact duration.
    float exposureAdaptationDeltaSeconds = -1.0f;
    // Active 3D physical dynamic voxels (incoming bolide clusters + flying/settled ballistic ejecta + rockfalls).
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> dynamicVoxels{};
    // Active 3D GPU raymarched volumetric impact, rockfall, and fissure plumes (zero 2D billboards).
    std::span<const engine::seismicMechanics::VolumetricPlumeInstance> volumetricPlumes{};
    // Instantaneous physical P/S/Rayleigh seismic displacement in chart (east, up, south) meters.
    glm::dvec3 seismicCameraDisplacementChartMeters{0.0, 0.0, 0.0};
    // Optional explicit depth target dimensions for offscreen passes whose depth texture is not device-owned.
    std::uint32_t depthTargetWidthPixels = 0U;
    std::uint32_t depthTargetHeightPixels = 0U;
};

class PlanetSurfaceRenderer {
  public:
    PlanetSurfaceRenderer() = default;
    ~PlanetSurfaceRenderer();
    PlanetSurfaceRenderer(const PlanetSurfaceRenderer&) = delete;
    PlanetSurfaceRenderer& operator=(const PlanetSurfaceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                            const SpaceSkyTextures& skyTextures,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters,
                            float aspectRatio, const SpaceSkyLayout& skyLayout,
                            const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                            const PlanetSurfaceDrawOptions& options = {});
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::size_t visibleChunkCount() const noexcept {
        return visibleChunks_.size();
    }

    [[nodiscard]] std::size_t cachedStaticChunkCount() const noexcept {
        return staticChunks_.size();
    }

    [[nodiscard]] std::size_t totalCachedStaticChunkCount() const noexcept {
        return chunkCache_.totalCachedStaticChunkCount();
    }

    [[nodiscard]] std::size_t dynamicFlowChunkCount() const noexcept {
        return resolvedDynamicEntries_.size();
    }

    [[nodiscard]] std::uint32_t heightfieldChunkCount() const noexcept {
        return staticBuffer_.drawCounts.heightfieldChunkCount + dynamicBuffer_.drawCounts.heightfieldChunkCount;
    }

    [[nodiscard]] std::size_t lastRemeshedStaticChunkCount() const noexcept {
        return lastRemeshedStaticChunkCount_;
    }

    [[nodiscard]] std::size_t lastRemeshedDynamicChunkCount() const noexcept {
        return lastRemeshedDynamicChunkCount_;
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return lastUploadedGeometryBytes_;
    }

    [[nodiscard]] double lastRemeshMilliseconds() const noexcept {
        return lastRemeshMilliseconds_;
    }

    [[nodiscard]] double lastGpuEncodeMilliseconds() const noexcept {
        return lastGpuEncodeMilliseconds_;
    }

    [[nodiscard]] double lastClipmapUpdateMilliseconds() const noexcept {
        return surfaceClipmap_.lastUpdateMilliseconds();
    }

    [[nodiscard]] std::size_t lastClipmapUpdatedTexelCount() const noexcept {
        return surfaceClipmap_.lastUpdatedTexelCount();
    }

    [[nodiscard]] float lastCameraExposureScale() const noexcept {
        return lastCameraExposureScale_;
    }

    [[nodiscard]] float lastTargetCameraExposureScale() const noexcept {
        return lastTargetCameraExposureScale_;
    }

    [[nodiscard]] HdrBloomPostProcess& hdrBloomPostProcess() noexcept {
        return hdrBloom_;
    }

    void setSurfaceLandingGeneration(std::uint64_t landingGeneration) noexcept {
        chunkCache_.setLandingGeneration(landingGeneration);
    }

    [[nodiscard]] bool matchesCommittedLandingGeneration(std::uint64_t landingGeneration) const noexcept {
        return chunkCache_.matchesCommittedLandingGeneration(landingGeneration);
    }

    [[nodiscard]] bool hasPendingProgressiveChunks() const noexcept {
        return chunkCache_.hasPendingProgressiveChunks();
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
    void prepareSurfaceGeometry(const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                const engine::surfaceExplorer::SurfaceRelief* relief, double displayTimeSeconds,
                                bool allowProgressiveChunkStreaming, bool waterRenderingVisible,
                                bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut);

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUGraphicsPipeline* surfacePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrSurfacePipeline_ = nullptr;
    PlanetSurfaceSkyRenderer skyRenderer_{};
    SDL_GPUBuffer* indices_ = nullptr;
    HdrBloomPostProcess hdrBloom_{};
    DynamicSurfaceVoxelRenderer dynamicVoxelRenderer_{};
    VolumetricPlumeRenderer volumetricPlumeRenderer_{};
    VolumetricCloudNoiseTextures volumetricCloudNoise_{};
    OceanWaveFieldTextures oceanWaveFieldTextures_{};
    AtmosphereLookupTextures atmosphereLookupTextures_{};
    PlanetWaterSurfaceRenderer waterSurfaceRenderer_{};
    SurfaceGeometryGpuBuffer staticBuffer_{};
    SurfaceGeometryGpuBuffer dynamicBuffer_{};
    std::unique_ptr<core::WorkQueue> workQueue_;
    SurfaceChunkCullingCache cullingCache_{};
    SurfaceChunkGeometryCache chunkCache_{};
    SurfaceLightingClipmap surfaceClipmap_{};
    std::vector<glm::vec4> visibleChunks_;
    std::vector<glm::vec4> staticChunks_;
    std::vector<glm::vec4> dynamicCandidates_;
    std::vector<glm::vec4> staticFallbackChunks_;
    std::vector<SurfaceUploadedChunkSignature> lastUploadedStaticEntrySignatures_;
    std::vector<SurfaceUploadedChunkSignature> lastUploadedDynamicEntrySignatures_;
    std::uint64_t lastUploadedStaticEpoch_ = 0U;
    bool hasUploadedStaticBuffer_ = false;
    bool hasUploadedDynamicBuffer_ = false;
    std::vector<SurfaceUploadedChunkSignature> pendingUploadedStaticEntrySignatures_;
    std::vector<SurfaceUploadedChunkSignature> pendingUploadedDynamicEntrySignatures_;
    std::uint64_t pendingUploadedStaticEpoch_ = 0U;
    bool hasPendingStaticUpload_ = false;
    bool hasPendingDynamicUpload_ = false;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedStaticEntries_;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedDynamicStaticOpaqueEntries_;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedDynamicEntries_;
    std::size_t lastRemeshedStaticChunkCount_ = 0U;
    std::size_t lastRemeshedDynamicChunkCount_ = 0U;
    std::size_t lastUploadedGeometryBytes_ = 0U;
    double lastRemeshMilliseconds_ = 0.0;
    double lastGpuEncodeMilliseconds_ = 0.0;
    CameraExposureAdaptationState exposureAdaptationState_{};
    std::chrono::steady_clock::time_point displayClockOrigin_{};
    bool hasDisplayClockOrigin_ = false;
    std::chrono::steady_clock::time_point lastExposureFrameTimestamp_{};
    bool hasExposureFrameTimestamp_ = false;
    float lastTargetCameraExposureScale_ = 0.94f;
    float lastCameraExposureScale_ = 0.94f;
};

} // namespace world
} // namespace derivean::render
