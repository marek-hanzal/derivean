#pragma once

#include "desktop/fn/DesktopFrameProfilerHooks.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-surface/fn/PackSurfaceThermalCycleUniforms.hpp"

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
    render::world::PlanetSurfaceDrawOptions options{
        .allowProgressiveChunkStreaming = true,
        .allowStaggeredClipmapReset = true,
        .clayGeometryMode = frame.clayGeometryMode,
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
        .liveSurfaceElapsedSeconds = frame.surface.localSurfacePhysicsElapsedSeconds,
        .localWindAndShelterParameters =
            {
                static_cast<float>(
                    scene.surfaceAudioTracking.latestOcclusion.shelteredWindVelocityChartMetersPerSecond.x),
                static_cast<float>(
                    scene.surfaceAudioTracking.latestOcclusion.shelteredWindVelocityChartMetersPerSecond.z),
                static_cast<float>(scene.surfaceAudioTracking.latestOcclusion.upwindWindExposureFraction),
                static_cast<float>(scene.surfaceAudioTracking.latestOcclusion.overheadSkyExposureFraction),
            },
        .enableGpuHistogramAutoExposure = true,
        .enableScreenSpaceContactShadows = true,
        .temporalSuperResolution =
            {
                .mode = frame.presentation.temporalResolutionMode,
                .fixedRenderScale = frame.presentation.temporalFixedRenderScale,
                .activeTargetFrameRateHertz = scene.unthrottledActiveTargetFrameRateHertz,
            },
    };
    render::world::applySurfaceThermalCycleToDrawOptions(options, frame.surface.thermalCycle,
                                                         frame.surface.thermalCycleActive);
    const double surfaceRadiusMeters = frame.status.snapshot ? frame.status.snapshot->reference.meanSurfaceRadiusMeters
                                                             : frame.surfaceMap->meanSurfaceRadiusMeters;
    const render::pipelineCache::PipelineCompilationSnapshot compilationBeforeDraw =
        graphicsDevice.pipelineCompilationSnapshot();
    const bool drawn = scene.surfaceRenderer.draw(
        commands, screen, depthTarget, scene.skyTextures, frame.surface.explorer, surfaceRadiusMeters,
        static_cast<float>(frame.aspectRatio), frame.spaceSky, frame.surface.relief.get(), options);
    if (drawn) {
        const render::pipelineCache::PipelineCompilationSnapshot compilationAfterDraw =
            graphicsDevice.pipelineCompilationSnapshot();
        const std::uint64_t compiledPipelineDelta =
            compilationAfterDraw.totalCompiledPipelineCount - compilationBeforeDraw.totalCompiledPipelineCount;
        const double compileStutterMilliseconds =
            static_cast<double>(compilationAfterDraw.totalCompilationNanoseconds -
                                compilationBeforeDraw.totalCompilationNanoseconds) *
            1.0e-6;
        graphicsDevice.recordFirstSurfaceFrameCompilation(compiledPipelineDelta, compileStutterMilliseconds);
        const auto surfaceTelemetry = scene.surfaceRenderer.telemetry();
        recordDesktopSurfaceGpuProfilerZones(scene.surfaceRenderer, surfaceTelemetry);
        const auto& fluidRenderer = scene.surfaceRenderer.gpuFluidRenderer();
        scene.planet.recordSurfaceRenderStatistics(SurfaceRenderStatistics{
            .visibleChunkCount = surfaceTelemetry.activeMeshletCount,
            .heightfieldChunkCount = surfaceTelemetry.activeMeshletCount,
            .activeVolumetricTileCount = surfaceTelemetry.brickPoolUsedCount,
            .activeFluidTileCount =
                (fluidRenderer.hasDrawableOpaqueFluid() || fluidRenderer.hasDrawableTranslucentFluid())
                    ? render::gpuFluid::gpuFluidMeshletTotalCount
                    : 0U,
            .activeTerrainTriangleCount = scene.surfaceRenderer.activeTerrainTriangleCount(),
            .activeTerrainDrawCallCount = scene.surfaceRenderer.activeTerrainDrawCallCount(),
            .lastTileBakeMilliseconds = scene.surfaceRenderer.lastTileBakeMilliseconds(),
            .lastGpuEncodeMilliseconds = surfaceTelemetry.lastGpuEncodeMilliseconds,
            .temporalSuperResolution = surfaceTelemetry.temporalSuperResolution,
        });
    }
    return drawn;
}

} // namespace derivean::application
