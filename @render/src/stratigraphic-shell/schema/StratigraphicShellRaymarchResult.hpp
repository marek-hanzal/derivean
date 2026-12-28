#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::stratigraphicShell {

// Layout-matched 64-byte GPU parity result corresponding 1:1 to StratigraphicShellRaymarchResult in
// @render/shader/stratigraphic-shell/StratigraphicShellBlock.slang (float4-packed for identical C++, Metal, and DXIL
// byte offsets without platform-specific float3 alignment padding).
struct alignas(16) StratigraphicShellRaymarchResult {
    // xyz: hitPositionMeters, w: displacedRayDepthMeters.
    glm::vec4 hitPositionAndDisplacedDepthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: surfaceUnitNormal, w: overhangSelfShadowVisibility [0..1].
    glm::vec4 surfaceNormalAndShadowVisibility{0.0f, 1.0f, 0.0f, 1.0f};
    // xyz: effectiveAlbedoRedGreenBlue, w: effectiveRoughness [0.05..0.99].
    glm::vec4 effectiveAlbedoAndRoughness{0.4f, 0.4f, 0.4f, 0.85f};
    float cementationFraction = 0.5f;
    float shellFadeWeight = 0.0f;
    std::uint32_t hitHorizonIndex = 0U;
    std::uint32_t hitValid = 0U;
};

static_assert(sizeof(StratigraphicShellRaymarchResult) == 64U);
static_assert(alignof(StratigraphicShellRaymarchResult) == 16U);
static_assert(offsetof(StratigraphicShellRaymarchResult, hitPositionAndDisplacedDepthMeters) == 0U);
static_assert(offsetof(StratigraphicShellRaymarchResult, surfaceNormalAndShadowVisibility) == 16U);
static_assert(offsetof(StratigraphicShellRaymarchResult, effectiveAlbedoAndRoughness) == 32U);
static_assert(offsetof(StratigraphicShellRaymarchResult, cementationFraction) == 48U);
static_assert(offsetof(StratigraphicShellRaymarchResult, shellFadeWeight) == 52U);
static_assert(offsetof(StratigraphicShellRaymarchResult, hitHorizonIndex) == 56U);
static_assert(offsetof(StratigraphicShellRaymarchResult, hitValid) == 60U);

} // namespace derivean::render::stratigraphicShell
