// Cohesive RAII orchestrator header (570 lines): owns all planetary surface sub-renderers (sky, aurora/airglow,
// horizon panorama, clipmap, Visibility Buffer, Virtual Shadow Maps, Band A Sparse SDF, PBR cache, adaptive terrain,
// unified fluid, surfels, contact shadows, visibility bitmask AO, epipolar god rays, TSR/DRS, GPU-driven telemetry, and
// filmic
// post-processing).
#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "aurora-airglow/service/AuroraAirglowRenderer.hpp"
#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-surfels/service/GpuSurfelRenderer.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "planet-surface/schema/GpuDrivenSceneTelemetry.hpp"
#include "planet-surface/schema/PlanetSurfaceClockAndExposureState.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfaceGpuMemoryBreakdown.hpp"
#include "planet-surface/schema/PlanetSurfaceRendererTelemetry.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "prismatic-meshlets/service/PrismaticColumnMeshletRenderer.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"
#include "render-graph/service/TransientGpuResourcePool.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "temporal-super-resolution/service/TemporalSuperResolutionPass.hpp"
#include "terrain-bounce/service/TerrainBounceRadianceMap.hpp"
#include "unified-fluid/service/UnifiedFluidPipelineRenderer.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"
#include "volumetric-clouds/service/VolumetricCloudAdvectionGrid.hpp"
#include "volumetric-fog/service/VolumetricFogRenderer.hpp"
#include "volumetric-shadows/service/VolumetricShadowMapRenderer.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>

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
                            const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                            float aspectRatio, const SpaceSkyLayout& skyLayout,
                            const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                            const PlanetSurfaceDrawOptions& options = {});
    void finishSubmission(bool wasSubmitted) noexcept;

    void pollCompletedReadbacks() noexcept {
        if (!surfaceResourcesInitialized_) {
            return;
        }
        liveMesoSurfaceTilePool_.pollCompletedReadbacks();
        sparseSignedDistanceRenderer_.pollCompletedReadbacks();
        virtualShadowMapRenderer_.pollCompletedReadbacks();
        virtualTerrainTexturingRenderer_.pollCompletedReadbacks();
        horizonPanoramaRenderer_.pollCompletedReadbacks();
        epipolarGodRaysRenderer_.pollCompletedReadbacks();
        visibilityBufferRenderer_.pollCompletedReadbacks();
    }

    [[nodiscard]] terrain::asyncReadback::AsyncGpuReadbackRingTelemetry mesoReadbackTelemetry() const noexcept {
        return surfaceResourcesInitialized_ ? liveMesoSurfaceTilePool_.readbackTelemetry()
                                            : terrain::asyncReadback::AsyncGpuReadbackRingTelemetry{};
    }

    [[nodiscard]] terrain::asyncReadback::AsyncGpuReadbackRingTelemetry collisionBubbleReadbackTelemetry()
        const noexcept {
        return surfaceResourcesInitialized_ ? sparseSignedDistanceRenderer_.collisionReadbackTelemetry()
                                            : terrain::asyncReadback::AsyncGpuReadbackRingTelemetry{};
    }

    [[nodiscard]] const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer() const noexcept {
        return adaptiveTerrainRenderer_;
    }

    [[nodiscard]] const prismaticMeshlets::PrismaticColumnMeshletRenderer& prismaticColumnMeshletRenderer()
        const noexcept {
        return prismaticColumnMeshletRenderer_;
    }

    [[nodiscard]] const gpuFluid::GpuFluidRenderer& gpuFluidRenderer() const noexcept {
        return gpuFluidRenderer_;
    }

    [[nodiscard]] const unifiedFluid::UnifiedFluidPipelineRenderer& unifiedFluidRenderer() const noexcept {
        return unifiedFluidRenderer_;
    }

    [[nodiscard]] unifiedFluid::UnifiedFluidPipelineRenderer& unifiedFluidRenderer() noexcept {
        return unifiedFluidRenderer_;
    }

    [[nodiscard]] const visibilityBuffer::VisibilityBufferRenderer& visibilityBufferRenderer() const noexcept {
        return visibilityBufferRenderer_;
    }

    [[nodiscard]] visibilityBuffer::VariableRateShadingTelemetry
    readbackVariableRateShadingTelemetrySynchronously() noexcept {
        return surfaceResourcesInitialized_
                   ? visibilityBufferRenderer_.readbackVariableRateShadingTelemetrySynchronously()
                   : visibilityBuffer::VariableRateShadingTelemetry{};
    }

    [[nodiscard]] const virtualShadowMaps::VirtualShadowMapRenderer& virtualShadowMapRenderer() const noexcept {
        return virtualShadowMapRenderer_;
    }

    [[nodiscard]] virtualShadowMaps::VirtualShadowMapRenderer& virtualShadowMapRenderer() noexcept {
        return virtualShadowMapRenderer_;
    }

    void invalidateVirtualShadowWorldRegion(const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
        virtualShadowMapRenderer_.invalidateWorldRegion(centerAnchorMeters, radiusMeters);
    }

    [[nodiscard]] const virtualTerrainTexturing::VirtualTerrainTexturingRenderer& virtualTerrainTexturingRenderer()
        const noexcept {
        return virtualTerrainTexturingRenderer_;
    }

    [[nodiscard]] virtualTerrainTexturing::VirtualTerrainTexturingRenderer& virtualTerrainTexturingRenderer() noexcept {
        return virtualTerrainTexturingRenderer_;
    }

    void invalidateVirtualTerrainWorldRegion(const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
        virtualTerrainTexturingRenderer_.invalidateWorldRegion(centerAnchorMeters, radiusMeters);
    }

    [[nodiscard]] const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer() const noexcept {
        return sparseSignedDistanceRenderer_;
    }

    [[nodiscard]] const terrain::meso_evolution::LiveMesoSurfaceTilePool& liveMesoSurfaceTilePool() const noexcept {
        return liveMesoSurfaceTilePool_;
    }

    [[nodiscard]] engine::surfaceInspection::LiveMesoInspectionSampler liveMesoInspectionSampler() const noexcept {
        return surfaceResourcesInitialized_ ? liveMesoSurfaceTilePool_.makeInspectionSampler()
                                            : engine::surfaceInspection::LiveMesoInspectionSampler{};
    }

    [[nodiscard]] terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoSurfaceTilePoolBindings()
        const noexcept {
        return liveMesoSurfaceTilePool_.bindings();
    }

    [[nodiscard]] const gpuSurfels::GpuSurfelRenderer& gpuSurfelRenderer() const noexcept {
        return gpuSurfelRenderer_;
    }

    [[nodiscard]] horizonPanorama::HorizonPanoramaRenderer& horizonPanoramaRenderer() noexcept {
        return horizonPanoramaRenderer_;
    }

    [[nodiscard]] const horizonPanorama::HorizonPanoramaRenderer& horizonPanoramaRenderer() const noexcept {
        return horizonPanoramaRenderer_;
    }

    [[nodiscard]] const SurfaceLightingClipmap& surfaceLightingClipmap() const noexcept {
        return surfaceClipmap_;
    }

    [[nodiscard]] const AtmosphereLookupTextures& atmosphereLookupTextures() const noexcept {
        return atmosphereLookupTextures_;
    }

    [[nodiscard]] const terrainBounce::TerrainBounceRadianceMap& terrainBounceRadianceMap() const noexcept {
        return terrainBounceRadianceMap_;
    }

    [[nodiscard]] const volumetricClouds::VolumetricCloudAdvectionGrid& volumetricCloudAdvectionGrid() const noexcept {
        return volumetricCloudAdvectionGrid_;
    }

    [[nodiscard]] const volumetricShadows::VolumetricShadowMapRenderer& volumetricShadowMapRenderer() const noexcept {
        return volumetricShadowMapRenderer_;
    }

    [[nodiscard]] const VolumetricCloudNoiseTextures& volumetricCloudNoiseTextures() const noexcept {
        return volumetricCloudNoise_;
    }

    [[nodiscard]] const PlanetSurfaceSkyRenderer& planetSurfaceSkyRenderer() const noexcept {
        return skyRenderer_;
    }

    void resetVolumetricCloudTemporalState() noexcept {
        skyRenderer_.resetTemporalHistory();
        volumetricCloudAdvectionGrid_.resetSimulationState();
    }

    [[nodiscard]] const proceduralPbrCache::ProceduralPbrTextureCache& proceduralPbrTextureCache() const noexcept {
        return proceduralPbrTextureCache_;
    }

    [[nodiscard]] std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>
    latestCollisionField() const noexcept {
        return sparseSignedDistanceRenderer_.latestCollisionField();
    }

    [[nodiscard]] std::size_t visibleChunkCount() const noexcept {
        return adaptiveTerrainRenderer_.isReadyForCurrentFrame() ? adaptiveTerrain::adaptiveTerrainMaximumLeafPatches
                                                                 : 0U;
    }

    [[nodiscard]] std::size_t culledVisibleLeafCount() const noexcept {
        return visibleChunkCount();
    }

    [[nodiscard]] std::uint32_t heightfieldChunkCount() const noexcept {
        return static_cast<std::uint32_t>(visibleChunkCount());
    }

    [[nodiscard]] std::size_t activeTerrainTriangleCount() const noexcept {
        return visibleChunkCount() * gpuMeshlets::gpuTerrainMeshletTotalTriangleCount;
    }

    [[nodiscard]] std::size_t activeTerrainDrawCallCount() const noexcept {
        return (adaptiveTerrainRenderer_.isReadyForCurrentFrame() ? 1U : 0U) +
               (gpuFluidRenderer_.hasDrawableOpaqueFluid() ? 1U : 0U) +
               (gpuFluidRenderer_.hasDrawableTranslucentFluid() ? 1U : 0U);
    }

    [[nodiscard]] double lastTileBakeMilliseconds() const noexcept {
        return adaptiveTerrainRenderer_.lastBuildEncodeMilliseconds() +
               gpuFluidRenderer_.lastSynthesisEncodeMilliseconds();
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return clockAndExposure_.lastUploadedGeometryBytes;
    }

    [[nodiscard]] double lastGpuEncodeMilliseconds() const noexcept {
        return clockAndExposure_.lastGpuEncodeMilliseconds;
    }

    [[nodiscard]] const GpuDrivenSceneTelemetry& gpuDrivenTelemetry() const noexcept {
        return gpuDrivenTelemetry_;
    }

    [[nodiscard]] bool synchronizeGpuDrivenTelemetry() noexcept;

    [[nodiscard]] PlanetSurfaceRendererTelemetry telemetry() const noexcept {
        const horizonPanorama::HorizonPanoramaTelemetry horizonTelemetry =
            surfaceResourcesInitialized_ ? horizonPanoramaRenderer_.telemetry()
                                         : horizonPanorama::HorizonPanoramaTelemetry{};
        const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionTelemetry bitmaskOcclusionTelemetry =
            surfaceResourcesInitialized_ ? visibilityBitmaskOcclusionRenderer_.telemetry()
                                         : visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionTelemetry{};
        const radianceCascades::RadianceCascadesTelemetry radianceCascadesTelemetry =
            surfaceResourcesInitialized_ ? radianceCascadesRenderer_.telemetry()
                                         : radianceCascades::RadianceCascadesTelemetry{};
        const epipolarGodRays::EpipolarGodRaysTelemetry epipolarTelemetry =
            surfaceResourcesInitialized_ ? epipolarGodRaysRenderer_.telemetry()
                                         : epipolarGodRays::EpipolarGodRaysTelemetry{};
        const volumetricFog::VolumetricFogTelemetry volumetricFogTelemetry =
            surfaceResourcesInitialized_ ? volumetricFogRenderer_.telemetry() : volumetricFog::VolumetricFogTelemetry{};
        const auroraAirglow::AuroraAirglowTelemetry auroraTelemetry =
            surfaceResourcesInitialized_ ? auroraAirglowRenderer_.telemetry() : auroraAirglow::AuroraAirglowTelemetry{};
        const visibilityBuffer::VariableRateShadingTelemetry variableRateTelemetry =
            surfaceResourcesInitialized_ ? visibilityBufferRenderer_.variableRateShadingTelemetry()
                                         : visibilityBuffer::VariableRateShadingTelemetry{};
        const renderGraph::TransientPoolTelemetry transientPoolTelemetrySnapshot =
            surfaceResourcesInitialized_ ? transientResourcePool_.telemetry() : renderGraph::TransientPoolTelemetry{};
        return PlanetSurfaceRendererTelemetry{
            .brickPoolUsedCount = 0U,
            .brickPoolCapacityCount = 0U,
            .activeMeshletCount = surfaceResourcesInitialized_ ? heightfieldChunkCount() : 0U,
            .activeSurfelBrickCount = 0U,
            .activeSurfelCount = 0U,
            .lastGpuEncodeMilliseconds =
                surfaceResourcesInitialized_ ? clockAndExposure_.lastGpuEncodeMilliseconds : 0.0,
            .horizonPanoramaSlicePassMilliseconds = horizonTelemetry.horizonPanoramaSlicePassMilliseconds,
            .horizonPanoramaCompositeMilliseconds = horizonTelemetry.horizonPanoramaCompositeMilliseconds,
            .horizonPanoramaCompletedSlices = horizonTelemetry.horizonPanoramaCompletedSlices,
            .horizonPanoramaActivePixelCount = horizonTelemetry.horizonPanoramaActivePixelCount,
            .visibilityBitmaskOcclusionPassMilliseconds =
                bitmaskOcclusionTelemetry.visibilityBitmaskOcclusionPassMilliseconds,
            .visibilityBitmaskOcclusionEnabled = bitmaskOcclusionTelemetry.visibilityBitmaskOcclusionEnabled,
            .radianceCascadesPassMilliseconds = radianceCascadesTelemetry.radianceCascadesPassMilliseconds,
            .radianceCascadesEnabled = radianceCascadesTelemetry.radianceCascadesEnabled,
            .epipolarGodRaysPassMilliseconds = epipolarTelemetry.epipolarGodRaysPassMilliseconds,
            .epipolarRaymarchedSampleFraction = epipolarTelemetry.epipolarRaymarchedSampleFraction,
            .epipolarGodRaysActive = epipolarTelemetry.epipolarGodRaysActive,
            .volumetricFogPassMilliseconds = volumetricFogTelemetry.volumetricFogPassMilliseconds,
            .volumetricFogActiveLocalLightCount = volumetricFogTelemetry.activeLocalLightCount,
            .volumetricFogActive = volumetricFogTelemetry.volumetricFogActive,
            .volumetricFogTemporalReprojected = volumetricFogTelemetry.temporalHistoryReprojected,
            .auroraAirglowEncodeMilliseconds = auroraTelemetry.auroraAirglowEncodeMilliseconds,
            .auroraAirglowActive = auroraTelemetry.auroraAirglowActive,
            .coarseVrsTileCount = variableRateTelemetry.coarseVrsTileCount,
            .fullRateTileCount = variableRateTelemetry.fullRateTileCount,
            .coarseVrsCoverageFraction = variableRateTelemetry.coarseVrsCoverageFraction,
            .vrsPassMilliseconds = variableRateTelemetry.vrsPassMilliseconds,
            .variableRateShadingEnabled = variableRateTelemetry.variableRateShadingEnabled,
            .asyncComputeOverlappedPassCount = transientPoolTelemetrySnapshot.asyncComputeOverlappedPassCount,
            .eliminatedComputeBarrierCount = transientPoolTelemetrySnapshot.eliminatedComputeBarrierCount,
            .asyncComputeCommandBufferCount = transientPoolTelemetrySnapshot.asyncComputeCommandBufferCount,
            .asyncComputeOverlapEnabled = transientPoolTelemetrySnapshot.asyncComputeOverlapEnabled,
            .temporalSuperResolution = surfaceResourcesInitialized_
                                           ? temporalSuperResolutionPass_.telemetry()
                                           : temporalSuperResolution::TemporalSuperResolutionTelemetry{},
            .virtualTerrainTexturing = surfaceResourcesInitialized_
                                           ? virtualTerrainTexturingRenderer_.telemetry()
                                           : virtualTerrainTexturing::VirtualTerrainTexturingTelemetry{},
            .renderGraphTransientPool = transientPoolTelemetrySnapshot,
            .unifiedFluid = surfaceResourcesInitialized_ ? unifiedFluidRenderer_.telemetry()
                                                         : unifiedFluid::UnifiedFluidTelemetry{},
        };
    }

    [[nodiscard]] const renderGraph::TransientGpuResourcePool& transientResourcePool() const noexcept {
        return transientResourcePool_;
    }

    [[nodiscard]] renderGraph::TransientPoolTelemetry transientPoolTelemetry() const noexcept {
        return surfaceResourcesInitialized_ ? transientResourcePool_.telemetry()
                                            : renderGraph::TransientPoolTelemetry{};
    }

    [[nodiscard]] const temporalSuperResolution::TemporalSuperResolutionPass& temporalSuperResolutionPass()
        const noexcept {
        return temporalSuperResolutionPass_;
    }

    [[nodiscard]] temporalSuperResolution::TemporalSuperResolutionTelemetry temporalSuperResolutionTelemetry()
        const noexcept {
        return surfaceResourcesInitialized_ ? temporalSuperResolutionPass_.telemetry()
                                            : temporalSuperResolution::TemporalSuperResolutionTelemetry{};
    }

    void resetTemporalSuperResolutionHistory() noexcept {
        temporalSuperResolutionPass_.resetHistory();
    }

    void recordObservedGpuFrameMilliseconds(double gpuFrameMilliseconds) noexcept {
        temporalSuperResolutionPass_.recordObservedGpuFrameMilliseconds(gpuFrameMilliseconds);
    }

    [[nodiscard]] double lastGpuUploadMilliseconds() const noexcept {
        return clockAndExposure_.lastGpuUploadMilliseconds;
    }

    [[nodiscard]] double lastDepthPrepassEncodeMilliseconds() const noexcept {
        return visibilityBufferRenderer_.lastVisibilityPassEncodeMilliseconds();
    }

    [[nodiscard]] double lastVisibilityPassEncodeMilliseconds() const noexcept {
        return visibilityBufferRenderer_.lastVisibilityPassEncodeMilliseconds();
    }

    [[nodiscard]] double lastVisibilityResolveEncodeMilliseconds() const noexcept {
        return visibilityBufferRenderer_.lastResolvePassEncodeMilliseconds();
    }

    [[nodiscard]] double lastDeferredShadingEncodeMilliseconds() const noexcept {
        return visibilityBufferRenderer_.lastDeferredShadingEncodeMilliseconds();
    }

    [[nodiscard]] std::size_t visibilityBufferAllocatedGpuBytes() const noexcept {
        return visibilityBufferRenderer_.allocatedGpuBytes();
    }

    [[nodiscard]] PlanetSurfaceGpuMemoryBreakdown allocatedGpuBytesBreakdown() const noexcept {
        if (!surfaceResourcesInitialized_) {
            return PlanetSurfaceGpuMemoryBreakdown{
                .filmicPostProcessBytes = filmicPostProcess_.allocatedGpuBytes(),
            };
        }
        return PlanetSurfaceGpuMemoryBreakdown{
            .visibilityBufferBytes = visibilityBufferRenderer_.allocatedGpuBytes(),
            .sparseSignedDistanceBytes = sparseSignedDistanceRenderer_.allocatedGpuBytes(),
            .liveMesoSurfaceTilePoolBytes = liveMesoSurfaceTilePool_.allocatedGpuBytes(),
            .adaptiveTerrainBytes = adaptiveTerrainRenderer_.allocatedGpuBytes(),
            .prismaticColumnMeshletsBytes = prismaticColumnMeshletRenderer_.allocatedGpuBytes(),
            .gpuFluidBytes = gpuFluidRenderer_.allocatedGpuBytes(),
            .unifiedFluidBytes = unifiedFluidRenderer_.allocatedGpuBytes(),
            .gpuSurfelsBytes = gpuSurfelRenderer_.allocatedGpuBytes(),
            .proceduralPbrTextureCacheBytes = proceduralPbrTextureCache_.allocatedGpuBytes(),
            .temporalSuperResolutionBytes = temporalSuperResolutionPass_.allocatedGpuBytes(),
            .filmicPostProcessBytes = filmicPostProcess_.allocatedGpuBytes(),
            .contactShadowsBytes = contactShadowsRenderer_.allocatedGpuBytes(),
            .visibilityBitmaskOcclusionBytes = visibilityBitmaskOcclusionRenderer_.allocatedGpuBytes(),
            .radianceCascadesBytes = radianceCascadesRenderer_.allocatedGpuBytes(),
            .surfaceLightingClipmapBytes = surfaceClipmap_.allocatedGpuBytes(),
            .planetSurfaceSkyBytes = skyRenderer_.allocatedGpuBytes(),
            .auroraAirglowBytes = auroraAirglowRenderer_.allocatedGpuBytes(),
            .horizonPanoramaBytes = horizonPanoramaRenderer_.allocatedGpuBytes(),
            .atmosphereLookupBytes = atmosphereLookupTextures_.allocatedGpuBytes(),
            .volumetricCloudNoiseBytes = volumetricCloudNoise_.allocatedGpuBytes(),
            .volumetricCloudAdvectionBytes = volumetricCloudAdvectionGrid_.allocatedGpuBytes(),
            .terrainBounceRadianceMapBytes = terrainBounceRadianceMap_.allocatedGpuBytes(),
            .volumetricBeerShadowMapBytes = volumetricShadowMapRenderer_.allocatedGpuBytes(),
            .oceanWaveFieldBytes = oceanWaveFieldTextures_.allocatedGpuBytes(),
            .dynamicSurfaceVoxelsBytes = dynamicVoxelRenderer_.allocatedGpuBytes(),
            .virtualShadowMapsBytes = virtualShadowMapRenderer_.allocatedGpuBytes(),
            .virtualTerrainTexturingBytes = virtualTerrainTexturingRenderer_.allocatedGpuBytes(),
            .epipolarGodRaysBytes = epipolarGodRaysRenderer_.allocatedGpuBytes(),
            .volumetricFogBytes = volumetricFogRenderer_.allocatedGpuBytes(),
            .renderGraphTransientPoolBytes = transientResourcePool_.allocatedGpuBytes(),
        };
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedGpuBytesBreakdown().totalBytes();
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

    [[nodiscard]] filmicPostProcess::FilmicPostProcess& filmicPostProcess() noexcept {
        return filmicPostProcess_;
    }

    [[nodiscard]] const filmicPostProcess::FilmicPostProcess& filmicPostProcess() const noexcept {
        return filmicPostProcess_;
    }

    [[nodiscard]] const contactShadows::ContactShadowsRenderer& contactShadowsRenderer() const noexcept {
        return contactShadowsRenderer_;
    }

    [[nodiscard]] const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer&
    visibilityBitmaskOcclusionRenderer() const noexcept {
        return visibilityBitmaskOcclusionRenderer_;
    }

    [[nodiscard]] const radianceCascades::RadianceCascadesRenderer& radianceCascadesRenderer() const noexcept {
        return radianceCascadesRenderer_;
    }

    [[nodiscard]] const epipolarGodRays::EpipolarGodRaysRenderer& epipolarGodRaysRenderer() const noexcept {
        return epipolarGodRaysRenderer_;
    }

    [[nodiscard]] epipolarGodRays::EpipolarGodRaysRenderer& epipolarGodRaysRenderer() noexcept {
        return epipolarGodRaysRenderer_;
    }

    [[nodiscard]] const volumetricFog::VolumetricFogRenderer& volumetricFogRenderer() const noexcept {
        return volumetricFogRenderer_;
    }

    [[nodiscard]] volumetricFog::VolumetricFogRenderer& volumetricFogRenderer() noexcept {
        return volumetricFogRenderer_;
    }

    [[nodiscard]] const auroraAirglow::AuroraAirglowRenderer& auroraAirglowRenderer() const noexcept {
        return auroraAirglowRenderer_;
    }

    void setSurfaceLandingGeneration(std::uint64_t landingGeneration) noexcept {
        clockAndExposure_.currentLandingGeneration = landingGeneration;
    }

    [[nodiscard]] bool matchesCommittedLandingGeneration(std::uint64_t landingGeneration) const noexcept {
        return clockAndExposure_.hasCommittedLandingGeneration &&
               clockAndExposure_.committedLandingGeneration == landingGeneration;
    }

    [[nodiscard]] bool hasPendingProgressiveChunks() const noexcept {
        return surfaceResourcesInitialized_ &&
               (surfaceClipmap_.hasPendingStaggeredReset() || liveMesoSurfaceTilePool_.hasPendingProgressiveTiles() ||
                sparseSignedDistanceRenderer_.hasPendingProgressiveBricks() ||
                sparseSignedDistanceRenderer_.hasPendingProgressiveClipmapRings() ||
                sparseSignedDistanceRenderer_.hasPendingCollisionReadback() ||
                proceduralPbrTextureCache_.hasPendingProgressiveBakes() ||
                horizonPanoramaRenderer_.hasPendingProgressiveSlices() ||
                virtualTerrainTexturingRenderer_.hasPendingProgressivePages());
    }

  private:
    [[nodiscard]] bool ensureSurfaceResourcesInitialized();
    void releaseSurfaceResources() noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    bool surfaceResourcesInitialized_ = false;
    bool frameUploadEpochOpen_ = false;
    PlanetSurfaceSkyRenderer skyRenderer_{};
    auroraAirglow::AuroraAirglowRenderer auroraAirglowRenderer_{};
    horizonPanorama::HorizonPanoramaRenderer horizonPanoramaRenderer_{};
    filmicPostProcess::FilmicPostProcess filmicPostProcess_{};
    contactShadows::ContactShadowsRenderer contactShadowsRenderer_{};
    visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer visibilityBitmaskOcclusionRenderer_{};
    radianceCascades::RadianceCascadesRenderer radianceCascadesRenderer_{};
    epipolarGodRays::EpipolarGodRaysRenderer epipolarGodRaysRenderer_{};
    volumetricFog::VolumetricFogRenderer volumetricFogRenderer_{};
    temporalSuperResolution::TemporalSuperResolutionPass temporalSuperResolutionPass_{};
    visibilityBuffer::VisibilityBufferRenderer visibilityBufferRenderer_{};
    virtualShadowMaps::VirtualShadowMapRenderer virtualShadowMapRenderer_{};
    virtualTerrainTexturing::VirtualTerrainTexturingRenderer virtualTerrainTexturingRenderer_{};
    terrain::meso_evolution::LiveMesoSurfaceTilePool liveMesoSurfaceTilePool_{};
    sparseSdf::SparseSignedDistanceRenderer sparseSignedDistanceRenderer_{};
    adaptiveTerrain::AdaptiveTerrainRenderer adaptiveTerrainRenderer_{};
    prismaticMeshlets::PrismaticColumnMeshletRenderer prismaticColumnMeshletRenderer_{};
    gpuFluid::GpuFluidRenderer gpuFluidRenderer_{};
    unifiedFluid::UnifiedFluidPipelineRenderer unifiedFluidRenderer_{};
    gpuSurfels::GpuSurfelRenderer gpuSurfelRenderer_{};
    proceduralPbrCache::ProceduralPbrTextureCache proceduralPbrTextureCache_{};
    DynamicSurfaceVoxelRenderer dynamicVoxelRenderer_{};
    VolumetricPlumeRenderer volumetricPlumeRenderer_{};
    VolumetricCloudNoiseTextures volumetricCloudNoise_{};
    OceanWaveFieldTextures oceanWaveFieldTextures_{};
    AtmosphereLookupTextures atmosphereLookupTextures_{};
    terrainBounce::TerrainBounceRadianceMap terrainBounceRadianceMap_{};
    volumetricClouds::VolumetricCloudAdvectionGrid volumetricCloudAdvectionGrid_{};
    volumetricShadows::VolumetricShadowMapRenderer volumetricShadowMapRenderer_{};
    std::shared_ptr<core::WorkQueue> sharedWorkQueue_;
    std::unique_ptr<core::WorkQueue> workQueue_;
    SurfaceLightingClipmap surfaceClipmap_{};
    PlanetSurfaceClockAndExposureState clockAndExposure_{};
    GpuDrivenSceneTelemetry gpuDrivenTelemetry_{};
    renderGraph::TransientGpuResourcePool transientResourcePool_{};
};

} // namespace world
} // namespace derivean::render
