#pragma once

#include "stratigraphic-shell/constant/StratigraphicShellConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::stratigraphicShell {

// Per-fragment input state for CPU mirror evaluation of Band B Slang stratigraphic shell raymarching.
struct StratigraphicShellRaymarchInput {
    glm::vec3 entryPositionMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 macroWallUnitNormal{1.0f, 0.0f, 0.0f};
    glm::vec3 viewRayDirectionUnit{-1.0f, 0.0f, 0.0f};
    glm::vec3 lightDirectionUnit{0.0f, 1.0f, 0.0f};
    float distanceFromObserverMeters = 4000.0f;
    std::uint32_t linearStepCount = defaultShellLinearStepCount;
    std::uint32_t binaryRefinementStepCount = defaultShellBinaryRefinementStepCount;
    std::uint32_t shadowStepCount = defaultShellSelfShadowStepCount;
};

} // namespace derivean::render::stratigraphicShell
