#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricFog {

// Matches Slang VolumetricFogInjectUniforms (144 bytes, std140) consumed by InjectVolumetricFogFroxels.comp.slang.
struct alignas(16) VolumetricFogInjectUniforms {
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    // xyz: currentEyeProjectedMeters - previousEyeProjectedMeters [m], w: stationary EMA temporal blend alpha.
    glm::vec4 cameraDisplacementAndTemporalAlpha{0.0f, 0.0f, 0.0f, 0.08f};
    // x: nearPlaneMeters, y: farPlaneMeters, z: log2(far / near), w: 1 / log2(far / near).
    glm::vec4 depthDistributionParameters{0.25f, 600.0f, 11.2288187f, 0.08905656f};
    // x: global density multiplier, y: aerial handoff start [m], z: aerial handoff end [m], w: droplet diameter [um].
    glm::vec4 densityAndHandoffParameters{1.0f, 400.0f, 600.0f, 10.0f};
    // xyz: froxel grid dimensions (160, 90, 64), w: monotonically advancing temporal blue-noise frame index.
    glm::uvec4 gridDimensionsAndFrameIndex{160U, 90U, 64U, 0U};
    // x: feature flag bitmask, y: active local dynamic light count, z: hierarchical depth mip count, w: reserved.
    glm::uvec4 featureFlagsAndLightCount{0U, 0U, 0U, 0U};
};

// Matches Slang VolumetricFogIntegrateUniforms (32 bytes, std140) consumed by IntegrateVolumetricFogFroxels.comp.slang.
struct alignas(16) VolumetricFogIntegrateUniforms {
    glm::vec4 depthDistributionParameters{0.25f, 600.0f, 11.2288187f, 0.08905656f};
    glm::uvec4 gridDimensionsAndActiveFlag{160U, 90U, 64U, 0U};
};

// Matches Slang VolumetricFogApplyUniforms (64 bytes, std140) consumed by ApplyVolumetricFog.frag.slang and
// GpuTranslucentFluid.frag.slang (for water-surface fog reflections).
struct alignas(16) VolumetricFogApplyUniforms {
    // x: nearPlaneMeters, y: farPlaneMeters, z: log2(far / near), w: 1 / log2(far / near).
    glm::vec4 depthDistributionParameters{0.25f, 600.0f, 11.2288187f, 0.08905656f};
    // x: cameraExposureScale, y: linearHdrOutputFlag (> 0.5), z: activeFlag (> 0.5), w: nearFadeMeters.
    glm::vec4 exposureAndOutputFlags{0.94f, 1.0f, 0.0f, 0.25f};
    // xy: active viewport origin [px], zw: inverse active viewport extent [1 / px].
    glm::vec4 viewportOriginAndInverseSize{0.0f, 0.0f, 0.0f, 0.0f};
    // xy: inverse depth target extent [1 / px], z: camera near plane [m], w: camera far plane [m].
    glm::vec4 targetInverseDimensionsAndPlanes{0.0f, 0.0f, 0.1f, 100000.0f};
};

// Committed previous-frame temporal state used to validate world-space froxel reprojection across camera motion,
// chart re-anchoring, time jumps, and landing transitions.
struct VolumetricFogTemporalHistoryState {
    bool valid = false;
    world::SurfaceFrameIdentity frameIdentity{};
    glm::mat4 unjitteredViewProjection{1.0f};
    glm::vec3 eyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 cameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 sunDirectionUnit{0.0f, 1.0f, 0.0f};
    float liveSurfaceElapsedSeconds = 0.0f;
    float atmospherePressureScale = 0.0f;
    float groundFogExtinction = 0.0f;
    float cloudCoverage = 0.0f;
    float lunarIrradianceScale = 0.0f;
    float densityMultiplier = 1.0f;
    bool solarEclipseActive = false;
};

static_assert(sizeof(VolumetricFogInjectUniforms) == 144U && alignof(VolumetricFogInjectUniforms) == 16U);
static_assert(sizeof(VolumetricFogIntegrateUniforms) == 32U && alignof(VolumetricFogIntegrateUniforms) == 16U);
static_assert(sizeof(VolumetricFogApplyUniforms) == 64U && alignof(VolumetricFogApplyUniforms) == 16U);

} // namespace derivean::render::volumetricFog
