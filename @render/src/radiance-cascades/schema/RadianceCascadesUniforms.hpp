#pragma once

#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::radianceCascades {

// Matches Slang RadianceCascadesFrameUniforms (432 bytes, std140).
struct alignas(16) RadianceCascadesFrameUniforms {
    // Current frame eye-relative view-projection matrix for clip-space ray projection.
    glm::mat4 currentViewProjection{1.0f};
    // Previous frame eye-relative view-projection matrix for temporal HDR scene radiance reprojection.
    glm::mat4 previousViewProjection{1.0f};
    // xyz: currentEyeProjectedMeters - previousEyeProjectedMeters, w: previousBounceDamping.
    glm::vec4 eyeDeltaAndBounceDamping{0.0f, 0.0f, 0.0f, 0.85f};
    // xyz: eyeProjectedMeters, w: planetRadiusMeters for inverse gnomonic off-screen clipmap lookup.
    glm::vec4 eyeMetersAndPlanetRadius{0.0f, 0.0f, 0.0f, 6371000.0f};
    // xyz: local sun unit direction, w: solar irradiance scale for Frame-0 analytical direct bounce fallback.
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    // Ambient molten skin thermal emission parameters matching PlanetSurfaceUniforms::ambientMoltenSkinParameters.
    glm::vec4 ambientMoltenSkinParameters{0.0f, 0.0f, 0.0f, 0.0f};
    // xy: previous active viewport origin UV in backing texture, zw: previous active viewport extent UV.
    glm::vec4 previousViewportOriginAndExtentCoordinate{0.0f, 0.0f, 1.0f, 1.0f};
    // xy: minimum half-texel-inset UV inside previous active viewport, zw: maximum inset UV.
    glm::vec4 previousColorBoundsTextureCoordinate{0.0f, 0.0f, 1.0f, 1.0f};
    // x: indirectGain, y: maximumSampleLuminance, z: fadeStartMeters, w: fadeEndMeters.
    glm::vec4 radianceGainAndFadeParameters{1.0f, 24.0f, 140.0f, 220.0f};
    // xy: sceneProxyMip0 dimensions, zw: cascadeAtlas dimensions (baseProbes * 4).
    glm::uvec4 sceneProxyAndAtlasDimensions{1U, 1U, 1U, 1U};
    // xy: Cascade 0 probe grid (baseProbesX, baseProbesY), zw: resolvedIrradianceTexture dimensions.
    glm::uvec4 baseProbeAndResolveDimensions{1U, 1U, 1U, 1U};
    // x: featureFlags, y: sceneProxyMipCount, z: maximumHierarchicalDepthMipLevel, w: cascadeCount.
    glm::uvec4 featureFlagsAndHierarchyCounts{0U, 4U, 0U, 4U};
    // xy: active resolve dispatch origin (texels), zw: active resolve dispatch extent (texels, including 1-texel pad).
    glm::uvec4 resolveDispatchBounds{0U, 0U, 1U, 1U};
    // World-space toroidal clipmap ring bounds and metrics for off-screen bounce fallback.
    world::SurfaceClipmapUniforms surfaceClipmap{};
};

static_assert(sizeof(RadianceCascadesFrameUniforms) == 432U);

// Matches Slang RadianceCascadesStepUniforms (32 bytes, std140).
struct alignas(16) RadianceCascadesStepUniforms {
    // x: cascadeIndex (0..3), y: probeGridWidth, z: probeGridHeight, w: angularDimension (4, 8, 16, 32).
    glm::uvec4 cascadeIndexAndGridDimensions{0U, 1U, 1U, 4U};
    // x: intervalStartMeters, y: intervalEndMeters, z: upperProbeGridWidth, w: upperProbeGridHeight.
    glm::vec4 intervalBoundsAndUpperGrid{0.05f, 2.0f, 1.0f, 1.0f};
};

static_assert(sizeof(RadianceCascadesStepUniforms) == 32U);

} // namespace derivean::render::radianceCascades
