#pragma once

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// 16-byte aligned uniform block matching SurfaceInitializeDomains.comp.slang (816 bytes).
struct alignas(16) SurfaceInitializeUniforms {
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 fallbackEnthalpyAndMaterial{2583.3333f, 0.0f, 83.0f, 2000.0f};
    glm::vec4 enthalpyBoundsAndScale{2.7255f, 2.7255f, 3533.3333f, 1.0f};
    glm::vec4 planetPatchParameters{0.0f, 6371000.0f, 2000.0f, 0.0f};
    std::array<glm::vec4, 8> crustReliefWaveVectorAndPhase{};
    glm::vec4 crustReliefAmplitudes03{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 crustReliefAmplitudes47{0.0f, 0.0f, 0.0f, 0.0f};
    std::array<glm::vec4, 12> waveModeKAndAmplitude{};
    std::array<glm::vec4, 12> waveModeTemporalAndThermal{};
    std::array<glm::vec4, 12> waveModeDirectionAndBand{};
};

static_assert(sizeof(SurfaceInitializeUniforms) == 51U * 16U, "SurfaceInitializeUniforms must match Slang layout");

} // namespace derivean::render::simulation
