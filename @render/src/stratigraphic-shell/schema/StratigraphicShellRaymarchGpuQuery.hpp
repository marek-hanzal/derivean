#pragma once

#include "stratigraphic-shell/constant/StratigraphicShellConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::stratigraphicShell {

// Layout-matched 80-byte GPU query payload consumed by StratigraphicShellEvaluate.comp.slang.
struct alignas(16) StratigraphicShellRaymarchGpuQuery {
    // xyz: entryPositionMeters, w: distanceFromObserverMeters.
    glm::vec4 entryPositionAndDistanceMeters{0.0f, 0.0f, 0.0f, 4000.0f};
    // xyz: macroWallUnitNormal, w: reservedZero.
    glm::vec4 macroWallUnitNormalAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    // xyz: viewRayDirectionUnit, w: reservedZero.
    glm::vec4 viewRayDirectionUnitAndReserved{-1.0f, 0.0f, 0.0f, 0.0f};
    // xyz: lightDirectionUnit, w: reservedZero.
    glm::vec4 lightDirectionUnitAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    std::uint32_t shellBlockIndex = 0U;
    std::uint32_t linearStepCount = defaultShellLinearStepCount;
    std::uint32_t binaryRefinementStepCount = defaultShellBinaryRefinementStepCount;
    std::uint32_t shadowStepCount = defaultShellSelfShadowStepCount;
};

static_assert(sizeof(StratigraphicShellRaymarchGpuQuery) == 80U);
static_assert(alignof(StratigraphicShellRaymarchGpuQuery) == 16U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, entryPositionAndDistanceMeters) == 0U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, macroWallUnitNormalAndReserved) == 16U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, viewRayDirectionUnitAndReserved) == 32U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, lightDirectionUnitAndReserved) == 48U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, shellBlockIndex) == 64U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, linearStepCount) == 68U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, binaryRefinementStepCount) == 72U);
static_assert(offsetof(StratigraphicShellRaymarchGpuQuery, shadowStepCount) == 76U);

} // namespace derivean::render::stratigraphicShell
