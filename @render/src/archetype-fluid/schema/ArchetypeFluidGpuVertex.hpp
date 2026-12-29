#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::archetypeFluid {

// Compact 64-byte GPU storage-buffer vertex matching ArchetypeFluidCommon.slang word-for-word (4 float4 words).
struct alignas(16) ArchetypeFluidGpuVertex {
    // x: eastMeters, y: fluidElevationMeters, z: southMeters, w: fluidDepthMeters.
    glm::vec4 chartPositionAndDepthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: unit surface normal in local chart axes (east, up, south), w: fluidTemperatureKelvin.
    glm::vec4 chartNormalAndTemperatureKelvin{0.0f, 1.0f, 0.0f, 288.15f};
    // x: fluidMeltFraction, y: surfaceIceCoverFraction, z: fluidPresenceWeight, w: flowVelocityMetersPerSecond.
    glm::vec4 meltIcePresenceAndVelocity{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: opticalAbsorptionRgb [1/m], w: coolingCrustSkinFraction.
    glm::vec4 opticalAbsorptionAndCrustSkin{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(ArchetypeFluidGpuVertex) == 64U);
static_assert(alignof(ArchetypeFluidGpuVertex) == 16U);

} // namespace derivean::render::archetypeFluid
