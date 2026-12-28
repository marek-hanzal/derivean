#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::stratigraphicShell {

// Layout-matched CPU parity result corresponding 1:1 to StratigraphicShellRaymarchResult in
// @render/shader/stratigraphic-shell/StratigraphicShellBlock.slang.
struct StratigraphicShellRaymarchResult {
    glm::vec3 hitPositionMeters{0.0f, 0.0f, 0.0f};
    float displacedRayDepthMeters = 0.0f;
    glm::vec3 surfaceUnitNormal{0.0f, 1.0f, 0.0f};
    float overhangSelfShadowVisibility = 1.0f;
    glm::vec3 effectiveAlbedoRedGreenBlue{0.4f, 0.4f, 0.4f};
    float effectiveRoughness = 0.85f;
    float cementationFraction = 0.5f;
    float shellFadeWeight = 0.0f;
    std::uint32_t hitHorizonIndex = 0U;
    bool hitValid = false;
};

} // namespace derivean::render::stratigraphicShell
