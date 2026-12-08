#pragma once

#include <array>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr std::uint32_t kShadowCascadeCount = 4U;
inline constexpr std::uint32_t kShadowCascadeResolution = 2048U;

// Fragment uniforms for 4-cascade rotated Poisson PCF terrain shadows (`ContinuumSurface.frag.slang`).
struct alignas(16) ShadowFragmentUniforms {
    std::array<glm::mat4, kShadowCascadeCount> lightViewProjectionMatrices{};
    glm::vec4 cascadeSplitsMeters{36.0f, 220.0f, 1500.0f, 12800.0f};
    glm::vec4 cascadeDepthBiases{0.00008f, 0.00012f, 0.00018f, 0.00026f};
    glm::vec4 shadowParams{
        1.0f / static_cast<float>(kShadowCascadeResolution),
        0.0f, // unused (per-cascade biases live in cascadeDepthBiases)
        0.0f, // active [0/1]
        0.0f, // reserved
    };
};
static_assert(sizeof(ShadowFragmentUniforms) == 304U);

} // namespace derivean::render::world
