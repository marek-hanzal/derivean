#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletVertex (80 bytes = 5 x float4).
struct alignas(16) GpuFluidMeshletVertex {
    glm::vec4 chartPositionAndDepthMeters{0.0f};
    glm::vec4 chartNormalAndTemperatureKelvin{0.0f, 1.0f, 0.0f, 288.0f};
    glm::vec4 meltIcePresenceAndVelocity{0.0f};
    glm::vec4 opticalAbsorptionAndCrustSkin{0.0f};
    glm::vec4 oceanWaveStateAndDirectionChart{0.0f};
};

static_assert(sizeof(GpuFluidMeshletVertex) == 80U && alignof(GpuFluidMeshletVertex) == 16U);

} // namespace derivean::render::gpuFluid
