#pragma once

#include <cstdint>

namespace derivean::render::stratigraphicShell {

// Policarpo, Oliveira, and Comba (2005, ACM SIGGRAPH I3D 2005, pp. 155-162; docs/credits.md) relief raymarch step
// budgets and grazing-angle regularization floor for Band B (3,072..65,536 m) steep stratigraphic walls.
inline constexpr std::uint32_t minimumShellRaymarchSteps = 4U;
inline constexpr std::uint32_t maximumShellRaymarchSteps = 8U;
inline constexpr std::uint32_t defaultShellLinearStepCount = 8U;
inline constexpr std::uint32_t defaultShellBinaryRefinementStepCount = 6U;
inline constexpr std::uint32_t defaultShellSelfShadowStepCount = 6U;
inline constexpr float minimumInwardViewCosine = 0.15f;

} // namespace derivean::render::stratigraphicShell
