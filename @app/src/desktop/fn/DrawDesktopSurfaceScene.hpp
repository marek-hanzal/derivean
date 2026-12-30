#pragma once

#include "desktop/schema/DesktopScene.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"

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
    static const engine::surfaceExplorer::SurfaceChunkStream emptyChunkStream{};
    const bool drawn = scene.surfaceRenderer.draw(
        commands, screen, depthTarget, scene.skyTextures, frame.surface.explorer, emptyChunkStream, surfaceRadiusMeters,
        static_cast<float>(frame.aspectRatio), frame.spaceSky, frame.surface.relief.get(), options);
    if (drawn) {
        scene.planet.updateLocalSignedDistanceCollisionField(scene.surfaceRenderer.latestCollisionField());
        const auto& tileManager = scene.surfaceRenderer.terrainTileManager();
        scene.planet.recordSurfaceRenderStats(SurfaceRenderStatistics{
            .visibleChunkCount = tileManager.activeTileCount(),
            .heightfieldChunkCount = static_cast<std::uint32_t>(tileManager.activeCdlodTileCount()),
            .activeVolumetricTileCount = tileManager.activeVolumetricTileCount(),
            .activeFluidTileCount = tileManager.activeFluidTileCount(),
            .activeTerrainTriangleCount = tileManager.activeTriangleCount(),
            .activeTerrainDrawCallCount = tileManager.activeDrawCallCount(),
            .lastTileBakeMilliseconds = tileManager.lastTileBakeMilliseconds(),
            .lastGpuEncodeMilliseconds = scene.surfaceRenderer.lastGpuEncodeMilliseconds(),
        });
    }
    return drawn;
}

} // namespace derivean::application
