#pragma once

#include "filmic-post-process/schema/FilmicPostProcessParameters.hpp"
#include "fluid-continuum/schema/FluidMaterialPropertyRow.hpp"
#include "fluid-continuum/schema/FluidParticleImpulseInjection.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionSettings.hpp"
#include "volumetric-clouds/schema/VolumetricCloudImpulse.hpp"
#include "volumetric-fog/schema/VolumetricFogLocalLight.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>
#include <span>

namespace derivean::render::world {

// Per-frame rendering options consumed by PlanetSurfaceRenderer::draw and its render passes.
struct PlanetSurfaceDrawOptions {
    bool allowProgressiveChunkStreaming = false;
    bool allowStaggeredClipmapReset = true;
    // Temporarily disabled by default in production while preserving the #616 3D surfel pipeline & GPU contract tests.
    bool enableThreeDimensionalSurfels = false;
    // Neutral matte grey pure-geometry clay shading (disables PBR textures, normal maps, and micro-bump).
    bool clayGeometryMode = false;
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
    // Optional interactive 3D volumetric cloud advection impulses (flight wake, volcanic updraft, shockwave, debug).
    std::span<const volumetricClouds::VolumetricCloudImpulse> volumetricCloudImpulses{};
    // Enables 4x4 Bayer quarter-resolution temporal reprojection on the volumetric cloud & sky compute layer (#624).
    bool enableTemporalCloudReprojection = true;
    // Instantaneous physical P/S/Rayleigh seismic displacement in chart (east, up, south) meters.
    glm::dvec3 seismicCameraDisplacementChartMeters{0.0, 0.0, 0.0};
    // Optional explicit depth target dimensions for offscreen passes whose depth texture is not device-owned.
    std::uint32_t depthTargetWidthPixels = 0U;
    std::uint32_t depthTargetHeightPixels = 0U;
    // Authoritative live surface playback clock [seconds] forwarded to deterministic GPU surface fluid & wave
    // animation.
    double liveSurfaceElapsedSeconds = 0.0;
    // CPU-authoritative Day-Time seasonal & diurnal temperature offsets [K]:
    // x: landSeasonalOffsetKelvin, y: landDiurnalAndEclipseOffsetKelvin,
    // z: fluidSeasonalOffsetKelvin, w: fluidDiurnalOffsetKelvin.
    glm::vec4 surfaceThermalCycleOffsetsKelvin{0.0f, 0.0f, 0.0f, 0.0f};
    // CPU-authoritative Day-Time cryosphere coupling parameters:
    // x: seasonalCryosphereMoistureSupply [0..1], y: surfaceFrostPotential [0..1],
    // z: precipitationSolidFraction [0..1], w: thermalCycleActiveFlag (> 0.5 when active).
    glm::vec4 surfaceThermalCycleCryosphere{0.0f, 0.0f, 0.0f, 0.0f};
    // CPU-authoritative 3D signed-distance sheltered prevailing wind & dry overhang shelter (#708):
    // xy: sheltered prevailing wind (east, south) [m/s], z: upwindWindExposureFraction [0..1],
    // w: overheadSkyExposureFraction [0..1].
    glm::vec4 localWindAndShelterParameters{0.0f, 0.0f, 1.0f, 1.0f};
    // Enables GPU 256-bin luminance histogram eye adaptation during the filmic post-process resolve.
    // Defaults to false so isolated headless photometric contract tests preserve fixed camera calibration.
    bool enableGpuHistogramAutoExposure = false;
    // Enables full-resolution Reverse-Z Screen-Space Contact Shadows and Bent Normals sky-dome ambient.
    bool enableScreenSpaceContactShadows = true;
    // Enables EGSR 2023 Visibility Bitmask Ambient Occlusion & 1-Bounce Screen-Space Indirect Micro-Bounce.
    bool enableVisibilityBitmaskOcclusion = true;
    // Enables Sannikov (2023-2024) 4-level Radiance Cascades noise-free multi-emitter indirect global illumination.
    bool enableRadianceCascades = true;
    // Enables Sparse Virtual Terrain Texturing (SVT) paged physical texture cache (falls back to analytic when false).
    bool enableVirtualTerrainTexturing = true;
    // Enables Yusov (SIGGRAPH 2013) Epipolar Sampling volumetric light shafts composited onto linear scene HDR.
    bool enableEpipolarGodRays = true;
    // Enables Frostbite / Wronski exponential-depth 160x90x64 RGBA16F 3D Froxel Volumetric Fog & God Rays (#622).
    bool enableVolumetricFroxelFog = true;
    // Continuous scalar multiplier on volumetric fog optical density (1.0 = canonical atmospheric state).
    float volumetricFogDensityMultiplier = 1.0f;
    // Optional explicit dynamic local volumetric lights (flares, sulfur flames, lightning line segments).
    std::span<const volumetricFog::VolumetricFogLocalLight> volumetricLocalLights{};
    // Enables Frostbite FrameGraph (O'Donnell GDC 2017) intra-frame transient GPU memory aliasing across
    // non-overlapping surface passes (disable only for forced non-aliased visual parity verification).
    bool enableRenderGraphTransientAliasing = true;
    // Enables RenderGraph Async Compute Overlap scheduling, wave-safe transient aliasing, merged disjoint-RW compute
    // encoders, and hardware compute/graphics concurrency (disable only for paired serial A/B verification).
    bool asyncComputeOverlapEnabled = true;
    // Enables submitting Wave-0 frame-independent atmospheric froxel compute and volumetric sky work on an early
    // auxiliary SDL_GPUCommandBuffer when asyncComputeOverlapEnabled is true so the GPU begins executing immediately
    // while the CPU encodes the remaining visibility, shadow, GI, and deferred passes (toggleable for paired A/B
    // benchmarking).
    bool enableAuxiliaryAsyncComputeCommandBuffer = true;
    // Enables Motion- & Fog-Guided 2x2 Variable Rate Shading (VRS) on peripheral fast-moving and deeply fogged
    // non-silhouette terrain tiles while locking the central 45% fovea and all silhouette/edge tiles at 1x1.
    bool enableVariableRateShading = true;
    // Enables Nanite-style 64-bit atomicMax compute software rasterization for sub-pixel micro-triangle terrain
    // meshlets (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; disable for HW-only A/B parity & speedup benchmarks).
    bool enableSoftwareMeshletRasterizer = true;
    // Optional threshold overrides [pixels] for software-rasterized micro-triangle classification (<= 0 uses defaults).
    float softwareMeshletMaximumTriangleSpanPixelsOverride = 0.0f;
    float softwareMeshletMaximumExtentPixelsOverride = 0.0f;
    // Selects the AgX display look baked into the 32x32x32 filmic lookup texture.
    filmicPostProcess::AgxLookPreset agxLookPreset = filmicPostProcess::AgxLookPreset::Punchy;
    // Optional explicit spatiotemporal blue-noise dither frame index override for deterministic exact-repeat A/B
    // comparisons; std::nullopt (production default) advances FilmicPostProcess's rolling blue-noise frame counter.
    std::optional<std::uint32_t> blueNoiseDitherFrameIndexOverride = std::nullopt;
    // Temporal Super-Resolution (TSR), Dynamic Resolution Scaling (60-100%), and live FPS governor configuration.
    temporalSuperResolution::TemporalSuperResolutionSettings temporalSuperResolution{};
    // Optional caller-observed GPU frame time [ms] fed into the 10-frame DRS governor (negative disables injection).
    double observedGpuFrameMilliseconds = -1.0;
    // Optional explicit destination color target format when colorTarget differs from live GraphicsDevice swapchain.
    SDL_GPUTextureFormat colorTargetFormatOverride = SDL_GPU_TEXTUREFORMAT_INVALID;
    // Optional explicit display output configuration forwarded to FilmicPostProcess::applyAndResolve.
    std::optional<device::SwapchainColorSpaceConfiguration> displayOutputOverride = std::nullopt;
    // Enables Unified Multi-Scale GPU Fluid Pipeline (#789 Layer A 2D Shallow-Water Clipmap, Layer B 3D PBF/MLS-MPM,
    // Layer C Truong & Yuksel Narrow-Range Surface), #724 Shoreline Water Surface Wavelets, and #730 Caustics/God-Rays.
    bool enableUnifiedGpuFluidPipeline = true;
    bool enableShorelineWavelets = true;
    bool enableRefractiveWaterCaustics = true;
    bool enableUnderwaterGodRays = true;
    // Optional deterministic step delta override [seconds] for unified fluid simulation (< 0 derives from elapsed
    // time).
    float explicitUnifiedFluidStepDeltaSecondsOverride = -1.0f;
    // Forces a clean reset of Layer A shallow-water clipmap, #724 wavelets, and Layer B 3D particle pool state.
    bool forceResetUnifiedFluidSimulation = false;
    // Optional uniform data-driven rheology row override for controlled fluid-regime verification.
    std::optional<engine::fluidContinuum::FluidMaterialPropertyRow> unifiedFluidMaterialOverride{};
    // Optional explicit physical impulse/source fluid injections (crater splash, conduit vent, waterfall source).
    std::span<const engine::fluidContinuum::FluidParticleImpulseInjection> fluidImpulseInjections{};
};

} // namespace derivean::render::world
