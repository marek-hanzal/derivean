#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchInput.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchResult.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::stratigraphicShell {

// Evaluate the smooth zero-pop distance envelope fading Band B stratigraphic shell raymarching to 0 at the 3,072 m
// Band A geometric handoff and approaching the 65,536 m Band C horizon seam.
[[nodiscard]] float evaluateStratigraphicShellDistanceFadeWeight(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    float distanceFromObserverMeters) noexcept;

// Evaluate the planet-fixed dipping stratigraphic elevation at chartPositionMeters matching Slang bit-for-bit.
[[nodiscard]] float evaluateStratigraphicShellElevationMeters(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    glm::vec3 chartPositionMeters) noexcept;

// Evaluate the planet-fixed primary and secondary joint cleavage phase fractions in [0..1) matching Slang bit-for-bit.
[[nodiscard]] glm::vec2 evaluateStratigraphicShellJointPhases(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    glm::vec3 chartPositionMeters) noexcept;

// Exact C++ parity reference evaluator mirroring @render/shader/stratigraphic-shell/StratigraphicShellRaymarch.slang
// (Policarpo, Oliveira, and Comba 2005, ACM SIGGRAPH I3D 2005, pp. 155-162; docs/credits.md).
[[nodiscard]] StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarchReference(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    const StratigraphicShellRaymarchInput& queryInput) noexcept;

} // namespace derivean::render::stratigraphicShell
