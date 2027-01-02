#pragma once

#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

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
    // Enables 16-phase Halton(2, 3) sub-pixel camera jitter, screen-space motion vectors, linear HDR TAA resolve,
    // and post-history FidelityFX RCAS sharpening before AgX tone mapping. Enabled by default in interactive desktop
    // play (PlanetSurfaceFrame::temporalAntialiasingEnabled = true); defaults false here so low-level pixel-exact
    // headless regression tests remain deterministic unjittered references unless explicitly opting in.
    bool temporalAntialiasingEnabled = false;
    // Enables half-resolution Band A (0..142 m) 1-bounce 3D SDF cone-traced global illumination with temporal
    // reprojection and depth+normal cross-bilateral filtering. Enabled by default; toggleable for A/B tests.
    bool sdfGlobalIlluminationEnabled = true;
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
};

} // namespace derivean::render::world
