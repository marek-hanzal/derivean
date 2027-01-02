#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

// Matches Slang UnifiedFluidSamplingUniforms (128 bytes = 8 x 16B std140).
// Bound to GpuTranslucentFluid vertex & fragment shaders and submerged optics passes.
struct alignas(16) UnifiedFluidSamplingUniforms {
    // For each ring r in [0..2]:
    // xy: ring origin chart coordinates [m] (west, north), z: cell spacing [m], w: active weight [0..1].
    glm::vec4 shallowWaterRingOriginsAndSpacing[3]{
        {0.0f, 0.0f, 1.0f, 0.0f},
        {0.0f, 0.0f, 8.0f, 0.0f},
        {0.0f, 0.0f, 40.0f, 0.0f},
    };
    // xy: shoreline wavelet domain origin chart [m] (west, north),
    // z: inverse domain span [1/m], w: wavelet active blend weight [0..1].
    glm::vec4 shorelineWaveletOriginSpanAndActive{0.0f, 0.0f, 1.0f / 512.0f, 0.0f};
    // x: elapsedSimulationSeconds [s], y: flowPatchCyclePeriodSeconds [s],
    // z: fluidRefractiveIndex (1.333 default), w: chromaticDispersionHalfSpread (0.0037 default).
    glm::vec4 fluidTimeCycleRefractiveAndDispersion{0.0f, 2.4f, 1.333f, 0.0037f};
    // x: localFluidSurfaceElevationMeters [m], y: cameraSubmersionDepthMeters [m] (> 0 when underwater),
    // z: localTurbidityFraction [0..1], w: underwaterSubmersionActiveFlag (> 0.5 when submerged).
    glm::vec4 underwaterCameraState{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: local underwater fluid optical absorption per meter [1/m],
    // w: local particulate volume backscatter coefficient [1/m].
    glm::vec4 underwaterAbsorptionAndBackscatter{0.340f, 0.0434f, 0.00635f, 0.002f};
    // x: featureFlags bitmask, y: activeThreeDimensionalParticleCount,
    // z: shallowWaterSimulationStepIndex, w: reserved.
    glm::uvec4 featureFlagsAndParticleCounters{0U, 0U, 0U, 0U};
};

static_assert(sizeof(UnifiedFluidSamplingUniforms) == 128U && alignof(UnifiedFluidSamplingUniforms) == 16U);

} // namespace derivean::render::unifiedFluid
