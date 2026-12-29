#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::archetypeFluid {

// Compact 80-byte GPU storage-buffer vertex matching ArchetypeFluidCommon.slang word-for-word (5 float4 words).
struct alignas(16) ArchetypeFluidGpuVertex {
    // x: eastMeters, y: fluidElevationMeters, z: southMeters, w: fluidDepthMeters.
    glm::vec4 chartPositionAndDepthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: unit surface normal in local chart axes (east, up, south), w: fluidTemperatureKelvin.
    glm::vec4 chartNormalAndTemperatureKelvin{0.0f, 1.0f, 0.0f, 288.15f};
    // x: fluidMeltFraction, y: surfaceIceCoverFraction, z: fluidPresenceWeight, w: flowVelocityMetersPerSecond.
    glm::vec4 meltIcePresenceAndVelocity{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: opticalAbsorptionRgb [1/m], w: coolingCrustSkinFraction.
    glm::vec4 opticalAbsorptionAndCrustSkin{0.0f, 0.0f, 0.0f, 0.0f};
    // x: oceanSignificantWaveHeightMeters, y: oceanPeakWavePeriodSeconds,
    // zw: dominant wave propagation unit vector projected into local chart axes (east, south).
    glm::vec4 oceanWaveStateAndDirectionChart{0.0f, 0.0f, 1.0f, 0.0f};
};

static_assert(sizeof(ArchetypeFluidGpuVertex) == 80U);
static_assert(alignof(ArchetypeFluidGpuVertex) == 16U);

} // namespace derivean::render::archetypeFluid
