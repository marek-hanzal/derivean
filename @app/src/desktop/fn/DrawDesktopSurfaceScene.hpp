#pragma once

#include "desktop/schema/DesktopScene.hpp"

#include <SDL3/SDL_gpu.h>
#include <span>

namespace derivean::application {

[[nodiscard]] inline bool drawDesktopSurfaceScene(render::device::GraphicsDevice& graphicsDevice,
                                                  SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen,
                                                  std::uint32_t width, std::uint32_t height, DesktopScene& scene) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(width, height);
    if (depthTarget == nullptr) {
        return false;
    }
    const auto& frame = *scene.prepared;
    if (!frame.status.snapshot && !frame.surfaceMap) {
        return false;
    }
    scene.surfaceRenderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);
    const auto& atmosphere = frame.surfaceAtmosphericRendering;
    // 3D surface rendering always uses physical solar, lunar, and atmospheric optics; frame.view.daylight
    // controls only orbital/flat-map solar vs. flat inspection lighting.
    const render::world::PlanetSurfaceDrawOptions options{
        .allowProgressiveChunkStreaming = true,
        .allowStaggeredClipmapReset = true,
        .temporalAntialiasingEnabled = frame.surface.temporalAntialiasingEnabled,
        .flashlightMode = frame.surface.flashlightMode,
        .surfaceAtmosphericPressureScale = static_cast<float>(atmosphere.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters = static_cast<float>(atmosphere.atmosphericScaleHeightMeters),
        .atmosphericOptics = atmosphere.atmosphericOptics,
        .viewport = frame.viewport,
        .dynamicVoxels =
            frame.surface.dynamicVoxels
                ? std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance>{*frame.surface.dynamicVoxels}
                : std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance>{},
        .volumetricPlumes =
            frame.surface.volumetricPlumes
                ? std::span<const engine::seismicMechanics::VolumetricPlumeInstance>{*frame.surface.volumetricPlumes}
                : std::span<const engine::seismicMechanics::VolumetricPlumeInstance>{},
        .seismicCameraDisplacementChartMeters = frame.surface.seismicCameraDisplacementChartMeters,
        .liveSurfaceElapsedSeconds = frame.surface.localElapsedSeconds,
    };
    const double surfaceRadiusMeters = frame.status.snapshot ? frame.status.snapshot->reference.meanSurfaceRadiusMeters
                                                             : frame.surfaceMap->meanSurfaceRadiusMeters;
    const bool drawn = scene.surfaceRenderer.draw(
        commands, screen, depthTarget, scene.skyTextures, frame.surface.explorer, surfaceRadiusMeters,
        static_cast<float>(frame.aspectRatio), frame.spaceSky, frame.surface.relief.get(), options);
    if (drawn) {
        const auto& meshletRenderer = scene.surfaceRenderer.gpuTerrainMeshletRenderer();
        const auto& fluidRenderer = scene.surfaceRenderer.gpuFluidRenderer();
        const auto& sdfRenderer = scene.surfaceRenderer.sparseSignedDistanceRenderer();
        scene.planet.recordSurfaceRenderStatistics(SurfaceRenderStatistics{
            .visibleChunkCount = meshletRenderer.totalMeshletCount(),
            .heightfieldChunkCount = meshletRenderer.totalMeshletCount(),
            .activeVolumetricTileCount = sdfRenderer.activeBrickCount(),
            .activeFluidTileCount =
                (fluidRenderer.hasDrawableOpaqueFluid() || fluidRenderer.hasDrawableTranslucentFluid())
                    ? render::gpuFluid::gpuFluidMeshletTotalCount
                    : 0U,
            .activeTerrainTriangleCount = scene.surfaceRenderer.activeTerrainTriangleCount(),
            .activeTerrainDrawCallCount = scene.surfaceRenderer.activeTerrainDrawCallCount(),
            .lastTileBakeMilliseconds = scene.surfaceRenderer.lastTileBakeMilliseconds(),
            .lastGpuEncodeMilliseconds = scene.surfaceRenderer.lastGpuEncodeMilliseconds(),
            .lastTemporalAntialiasingEncodeMilliseconds =
                scene.surfaceRenderer.lastTemporalAntialiasingEncodeMilliseconds(),
            .temporalAntialiasingAllocatedGpuBytes = scene.surfaceRenderer.temporalAntialiasingAllocatedGpuBytes(),
        });
    }
    return drawn;
}

} // namespace derivean::application
