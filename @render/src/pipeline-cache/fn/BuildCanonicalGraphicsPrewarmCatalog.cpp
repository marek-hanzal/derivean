// Cohesive canonical graphics pipeline pre-warm catalog (359 lines): registers all shipping surface, deferred tile,
// coarse VRS, sky, fluid, shadow, horizon panorama, epipolar god rays, TSR RCAS, SDR/EDR/HDR10 filmic composite, and UI
// PSOs.
#include "pipeline-cache/fn/BuildCanonicalGraphicsPrewarmCatalog.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/fn/AcquireEpipolarGodRaysPipelines.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "filmic-post-process/fn/CreateFilmicPostProcessResources.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "horizon-panorama/fn/AcquireHorizonPanoramaPipelines.hpp"
#include "interface-backend/fn/BuildInterfaceOverlayPipeline.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "planet-surface/fn/AcquireVolumetricPlumePipeline.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "temporal-super-resolution/fn/AcquireTemporalSuperResolutionPipelines.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/fn/AcquireUnifiedFluidPipelines.hpp"
#include "virtual-shadow-maps/fn/AcquireVirtualShadowMapPipelines.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/fn/VolumetricFogResourceHelpers.hpp"

#include <utility>

namespace derivean::render::pipelineCache {
namespace {

using engine::stringIdentifier::CompileTimeStringIdentifier;
using engine::stringIdentifier::hashStringIdentifier;

void pushGraphicsTask(std::vector<PipelinePrewarmTask>& tasksOut, std::string_view cacheName,
                      SDL_GPUTextureFormat colorTargetFormat, std::uint32_t priorityTier,
                      std::function<bool(const device::GraphicsDevice&)> compileTask) {
    tasksOut.push_back(PipelinePrewarmTask{
        .pipelineKind = CachedPipelineKind::Graphics,
        .pipelineIdentifierHash64 = hashStringIdentifier(cacheName).value,
        .colorTargetFormat = static_cast<std::uint32_t>(colorTargetFormat),
        .priorityTier = priorityTier,
        .compileTask = std::move(compileTask),
    });
}

void appendSurfaceVisibilityRasterTasks(std::vector<PipelinePrewarmTask>& tasksOut) {
    constexpr SDL_GPUTextureFormat visibilityFormat = visibilityBuffer::visibilityPayloadTextureFormat;
    pushGraphicsTask(tasksOut, "adaptive-terrain-visibility", visibilityFormat, 1U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         constexpr device::ShaderLoadSpecification vertexSpecification{
                             .resourcePath = "shader/adaptive-terrain/AdaptiveTerrainVisibility.vert",
                             .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                             .storageBufferCount = 3U,
                             .uniformBufferCount = 1U,
                         };
                         constexpr device::ShaderLoadSpecification fragmentSpecification{
                             .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
                             .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                         };
                         return world::acquireSurfaceDepthGraphicsPipeline(
                                    graphicsDevice, "adaptive-terrain-visibility", visibilityFormat,
                                    vertexSpecification, fragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
                                    SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "gpu-terrain-meshlet-visibility", visibilityFormat, 2U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireVisibilityRasterPipeline(
                                    graphicsDevice, "gpu-terrain-meshlet-visibility",
                                    "shader/gpu-meshlets/GpuTerrainMeshletVisibility.vert", 3U, 2U,
                                    "shader/gpu-meshlets/GpuTerrainMeshletVisibility.frag",
                                    SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "gpu-terrain-meshlet-visibility-no-cutout", visibilityFormat, 2U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireVisibilityRasterPipeline(
                                    graphicsDevice, "gpu-terrain-meshlet-visibility-no-cutout",
                                    "shader/gpu-meshlets/GpuTerrainMeshletVisibility.vert", 3U, 2U,
                                    "shader/gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
                                    SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "prismatic-column-meshlet-visibility", visibilityFormat, 2U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireVisibilityRasterPipeline(
                                    graphicsDevice, "prismatic-column-meshlet-visibility",
                                    "shader/prismatic-meshlets/PrismaticColumnMeshletVisibility.vert", 1U, 1U,
                                    "shader/prismatic-meshlets/PrismaticColumnMeshletVisibility.frag",
                                    SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "gpu-fluid-opaque-visibility", visibilityFormat, 2U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireVisibilityRasterPipeline(
                                    graphicsDevice, "gpu-fluid-opaque-visibility",
                                    "shader/gpu-fluid/GpuOpaqueFluidVisibility.vert", 2U, 2U,
                                    "shader/gpu-fluid/GpuOpaqueFluidVisibility.frag", SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "visibility-buffer-dynamic-voxel", visibilityFormat, 1U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireVisibilityRasterPipeline(
                                    graphicsDevice, "visibility-buffer-dynamic-voxel",
                                    "shader/visibility-buffer/DynamicSurfaceVoxelVisibility.vert", 3U, 1U,
                                    "shader/visibility-buffer/VisibilityWriteInstanced.frag",
                                    SDL_GPU_CULLMODE_BACK) != nullptr;
                     });
}

template <typename AddForFormatCallback>
void forEachDistinctTargetFormat(SDL_GPUTextureFormat firstFormat, SDL_GPUTextureFormat secondFormat,
                                 AddForFormatCallback&& callback) {
    callback(firstFormat);
    if (secondFormat != firstFormat) {
        callback(secondFormat);
    }
}

void appendDeferredAndVirtualShadowTasks(SDL_GPUTextureFormat swapchainFormat,
                                         std::vector<PipelinePrewarmTask>& tasksOut) {
    constexpr SDL_GPUTextureFormat hdrFormat = filmicPostProcess::hdrSceneTextureFormat;
    const auto pushDeferredPair = [&](CompileTimeStringIdentifier cacheIdentifier,
                                      CompileTimeStringIdentifier fragmentPath) {
        forEachDistinctTargetFormat(hdrFormat, swapchainFormat, [&](SDL_GPUTextureFormat targetFormat) {
            pushGraphicsTask(
                tasksOut, cacheIdentifier.debugTextView(), targetFormat, 1U,
                [cacheIdentifier, fragmentPath, targetFormat](const device::GraphicsDevice& graphicsDevice) {
                    return visibilityBuffer::acquireDeferredSurfaceShadingPipeline(
                               graphicsDevice, cacheIdentifier, targetFormat, fragmentPath, 4U) != nullptr;
                });
        });
    };
    pushDeferredPair("visibility-buffer-deferred-full", "shader/visibility-buffer/DeferredSurfaceShadingFull.frag");
    pushDeferredPair("visibility-buffer-deferred-fast-froxel",
                     "shader/visibility-buffer/DeferredSurfaceShadingFastFroxel.frag");
    pushDeferredPair("visibility-buffer-deferred-clay", "shader/visibility-buffer/DeferredSurfaceShadingClay.frag");

    const auto pushDeferredTileHdr = [&](CompileTimeStringIdentifier cacheIdentifier,
                                         CompileTimeStringIdentifier fragmentPath) {
        pushGraphicsTask(tasksOut, cacheIdentifier.debugTextView(), hdrFormat, 1U,
                         [cacheIdentifier, fragmentPath](const device::GraphicsDevice& graphicsDevice) {
                             return visibilityBuffer::acquireDeferredSurfaceShadingPipeline(
                                        graphicsDevice, cacheIdentifier, hdrFormat, fragmentPath, 4U, true) != nullptr;
                         });
    };
    pushDeferredTileHdr("visibility-buffer-tile-fast-virtual-terrain",
                        "shader/visibility-buffer/DeferredTileFastVirtualTerrain.frag");
    pushDeferredTileHdr("visibility-buffer-tile-fast-dry-single",
                        "shader/visibility-buffer/DeferredTileFastDrySingle.frag");
    pushDeferredTileHdr("visibility-buffer-tile-fast-dry-dual",
                        "shader/visibility-buffer/DeferredTileFastDryDual.frag");
    pushDeferredTileHdr("visibility-buffer-tile-fast-wet-single",
                        "shader/visibility-buffer/DeferredTileFastWetSingle.frag");
    pushDeferredTileHdr("visibility-buffer-tile-fast-dry-triplanar",
                        "shader/visibility-buffer/DeferredTileFastDryTriplanar.frag");
    pushDeferredTileHdr("visibility-buffer-tile-general-fast-froxel",
                        "shader/visibility-buffer/DeferredTileGeneralFastFroxel.frag");
    pushDeferredTileHdr("visibility-buffer-tile-clay", "shader/visibility-buffer/DeferredTileClay.frag");

    const auto pushDeferredCoarseVrsTileHdr = [&](CompileTimeStringIdentifier cacheIdentifier,
                                                  CompileTimeStringIdentifier fragmentPath) {
        pushGraphicsTask(tasksOut, cacheIdentifier.debugTextView(), hdrFormat, 1U,
                         [cacheIdentifier, fragmentPath](const device::GraphicsDevice& graphicsDevice) {
                             return visibilityBuffer::acquireDeferredCoarseVrsShadingPipeline(
                                        graphicsDevice, cacheIdentifier, hdrFormat, fragmentPath, 4U) != nullptr;
                         });
    };
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-fast-virtual-terrain",
                                 "shader/visibility-buffer/DeferredTileCoarseFastVirtualTerrain.frag");
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-fast-dry-single",
                                 "shader/visibility-buffer/DeferredTileCoarseFastDrySingle.frag");
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-fast-dry-dual",
                                 "shader/visibility-buffer/DeferredTileCoarseFastDryDual.frag");
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-fast-wet-single",
                                 "shader/visibility-buffer/DeferredTileCoarseFastWetSingle.frag");
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-fast-dry-triplanar",
                                 "shader/visibility-buffer/DeferredTileCoarseFastDryTriplanar.frag");
    pushDeferredCoarseVrsTileHdr("visibility-buffer-tile-coarse-general-fast-froxel",
                                 "shader/visibility-buffer/DeferredTileCoarseGeneralFastFroxel.frag");
    pushGraphicsTask(tasksOut, "visibility-buffer-tile-coarse-vrs-composite", hdrFormat, 1U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return visibilityBuffer::acquireDeferredCoarseVrsCompositePipeline(graphicsDevice,
                                                                                            hdrFormat) != nullptr;
                     });

    pushGraphicsTask(tasksOut, "virtual-shadow-maps-clear-dirty-pages", SDL_GPU_TEXTUREFORMAT_D32_FLOAT, 1U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         constexpr device::ShaderLoadSpecification vertexSpecification{
                             .resourcePath = "shader/virtual-shadow-maps/ClearVirtualShadowDirtyPages.vert",
                             .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                             .storageBufferCount = 1U,
                             .uniformBufferCount = 0U,
                         };
                         constexpr device::ShaderLoadSpecification fragmentSpecification{
                             .resourcePath = "shader/virtual-shadow-maps/VirtualShadowDepthOnly.frag",
                             .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                         };
                         return virtualShadowMaps::detail::acquireVirtualShadowDepthGraphicsPipeline(
                                    graphicsDevice, "virtual-shadow-maps-clear-dirty-pages", vertexSpecification,
                                    fragmentSpecification, SDL_GPU_COMPAREOP_ALWAYS, SDL_GPU_CULLMODE_NONE,
                                    true) != nullptr;
                     });
    pushGraphicsTask(tasksOut, "virtual-shadow-maps-render-dirty-pages", SDL_GPU_TEXTUREFORMAT_D32_FLOAT, 1U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         constexpr device::ShaderLoadSpecification vertexSpecification{
                             .resourcePath = "shader/virtual-shadow-maps/RenderVirtualShadowPage.vert",
                             .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                             .storageBufferCount = 4U,
                             .uniformBufferCount = 2U,
                         };
                         constexpr device::ShaderLoadSpecification fragmentSpecification{
                             .resourcePath = "shader/virtual-shadow-maps/RenderVirtualShadowPage.frag",
                             .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                         };
                         return virtualShadowMaps::detail::acquireVirtualShadowDepthGraphicsPipeline(
                                    graphicsDevice, "virtual-shadow-maps-render-dirty-pages", vertexSpecification,
                                    fragmentSpecification, SDL_GPU_COMPAREOP_LESS, SDL_GPU_CULLMODE_BACK,
                                    false) != nullptr;
                     });
}

} // namespace

void appendCanonicalGraphicsPipelinePrewarmTasks(SDL_GPUTextureFormat swapchainFormat,
                                                 std::vector<PipelinePrewarmTask>& tasksOut) {
    constexpr SDL_GPUTextureFormat hdrFormat = filmicPostProcess::hdrSceneTextureFormat;
    constexpr SDL_GPUTextureFormat fluidHdrFormat = gpuFluid::gpuFluidHdrColorFormat;
    tasksOut.reserve(tasksOut.size() + 48U);

    // Tier 0: Orbital globe + Filmic post-process pipelines.
    forEachDistinctTargetFormat(hdrFormat, swapchainFormat, [&](SDL_GPUTextureFormat targetFormat) {
        pushGraphicsTask(tasksOut, "ThermalGlobePipeline", targetFormat, 0U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return world::acquireThermalGlobePipeline(graphicsDevice, targetFormat) != nullptr;
                         });
    });
    pushGraphicsTask(tasksOut, "filmic-post-process-dual-kawase-upsample", hdrFormat, 0U,
                     [](const device::GraphicsDevice& graphicsDevice) {
                         return graphicsDevice.acquireCachedGraphicsPipeline(
                                    "filmic-post-process-dual-kawase-upsample", hdrFormat,
                                    [&graphicsDevice](SDL_GPUDevice* gpuDevice) {
                                        return filmicPostProcess::buildDualKawaseUpsamplePipeline(graphicsDevice,
                                                                                                  gpuDevice, hdrFormat);
                                    }) != nullptr;
                     });
    const auto forEachDistinctDisplayTargetFormat = [&](auto&& callback) {
        callback(swapchainFormat);
        if (hdrFormat != swapchainFormat) {
            callback(hdrFormat);
        }
        constexpr SDL_GPUTextureFormat hdr10Format = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM;
        if (hdr10Format != swapchainFormat && hdr10Format != hdrFormat) {
            callback(hdr10Format);
        }
    };
    forEachDistinctDisplayTargetFormat([&](SDL_GPUTextureFormat displayFormat) {
        pushGraphicsTask(tasksOut, "filmic-post-process-composite", displayFormat, 0U,
                         [displayFormat](const device::GraphicsDevice& graphicsDevice) {
                             return graphicsDevice.acquireCachedGraphicsPipeline(
                                        "filmic-post-process-composite", displayFormat,
                                        [&graphicsDevice, displayFormat](SDL_GPUDevice* gpuDevice) {
                                            return filmicPostProcess::buildFilmicCompositePipeline(
                                                graphicsDevice, gpuDevice, displayFormat);
                                        }) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "ui/interfaceOverlay", displayFormat, 0U,
                         [displayFormat](const device::GraphicsDevice& graphicsDevice) {
                             return interfaceBackend::acquireInterfaceOverlayPipeline(graphicsDevice, displayFormat) !=
                                    nullptr;
                         });
    });

    // Tier 1 & 2: Visibility rasterization, Deferred shading, Virtual Shadow Maps.
    appendSurfaceVisibilityRasterTasks(tasksOut);
    appendDeferredAndVirtualShadowTasks(swapchainFormat, tasksOut);

    // Tier 2: Sky, Plumes, Translucent Fluid, Horizon Panorama, Temporal Super-Resolution RCAS.
    forEachDistinctTargetFormat(hdrFormat, swapchainFormat, [&](SDL_GPUTextureFormat targetFormat) {
        pushGraphicsTask(tasksOut, "planet-surface-sky", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return world::acquirePlanetSurfacePipeline(
                                        graphicsDevice, world::PlanetSurfacePipelineKind::AtmosphericSky,
                                        targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "planet-surface-vacuum-sky", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return world::acquirePlanetSurfacePipeline(graphicsDevice,
                                                                        world::PlanetSurfacePipelineKind::VacuumSky,
                                                                        targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "planet-surface-volumetric-plumes", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return world::acquireVolumetricPlumePipeline(graphicsDevice, targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "horizon-panorama-composite", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return horizonPanorama::acquireHorizonPanoramaCompositePipeline(
                                        graphicsDevice, "horizon-panorama-composite", targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "epipolar-god-rays-composite", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return epipolarGodRays::acquireEpipolarGodRaysCompositePipeline(
                                        graphicsDevice, epipolarGodRays::epipolarCompositePipelineCacheIdentifier,
                                        targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, "volumetric-fog-apply", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return volumetricFog::acquireVolumetricFogApplyPipeline(graphicsDevice, targetFormat) !=
                                    nullptr;
                         });
        pushGraphicsTask(tasksOut, "temporal-super-resolution-rcas", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return temporalSuperResolution::acquireTemporalSuperResolutionSharpeningPipeline(
                                        graphicsDevice, targetFormat) != nullptr;
                         });
    });
    forEachDistinctTargetFormat(fluidHdrFormat, swapchainFormat, [&](SDL_GPUTextureFormat targetFormat) {
        pushGraphicsTask(tasksOut, "gpu-fluid-translucent", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return gpuFluid::acquireTranslucentGpuFluidPipeline(graphicsDevice, targetFormat) !=
                                    nullptr;
                         });
        pushGraphicsTask(tasksOut, "gpu-fluid-opaque-scene-downsample", targetFormat, 2U,
                         [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return gpuFluid::acquireOpaqueSceneDownsamplePipeline(graphicsDevice, targetFormat) !=
                                    nullptr;
                         });
        pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidCompositeNarrowRangePipelineKey.debugTextView(),
                         targetFormat, 2U, [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return unifiedFluid::acquireUnifiedFluidCompositeNarrowRangePipeline(
                                        graphicsDevice, targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidSubmergedCausticsPipelineKey.debugTextView(), targetFormat,
                         2U, [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return unifiedFluid::acquireUnifiedFluidSubmergedCausticsPipeline(graphicsDevice,
                                                                                               targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidUnderwaterExtinctionPipelineKey.debugTextView(),
                         targetFormat, 2U, [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return unifiedFluid::acquireUnifiedFluidUnderwaterExtinctionPipeline(
                                        graphicsDevice, targetFormat) != nullptr;
                         });
        pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidUnderwaterGodRaysPipelineKey.debugTextView(), targetFormat,
                         2U, [targetFormat](const device::GraphicsDevice& graphicsDevice) {
                             return unifiedFluid::acquireUnifiedFluidUnderwaterGodRaysPipeline(graphicsDevice,
                                                                                               targetFormat) != nullptr;
                         });
    });
    pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidSplatDepthPipelineKey.debugTextView(),
                     unifiedFluid::unifiedFluidSingleFloatFormat, 2U, [](const device::GraphicsDevice& graphicsDevice) {
                         return unifiedFluid::acquireUnifiedFluidSplatParticleDepthPipeline(graphicsDevice) != nullptr;
                     });
    pushGraphicsTask(tasksOut, unifiedFluid::unifiedFluidSplatThicknessPipelineKey.debugTextView(),
                     unifiedFluid::unifiedFluidHalfSingleFormat, 2U, [](const device::GraphicsDevice& graphicsDevice) {
                         return unifiedFluid::acquireUnifiedFluidSplatParticleThicknessPipeline(graphicsDevice) !=
                                nullptr;
                     });
}

} // namespace derivean::render::pipelineCache
