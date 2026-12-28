#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchInput.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchResult.hpp"

namespace derivean::render::stratigraphicShell {

// Evaluate the smooth zero-pop distance envelope fading Band B stratigraphic shell raymarching to 0 at the 3 km
// Band A geometric handoff and approaching the 60 km Band C horizon seam.
[[nodiscard]] float evaluateStratigraphicShellDistanceFadeWeight(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    float distanceFromObserverMeters) noexcept;

// Exact C++ parity reference evaluator mirroring @render/shader/stratigraphic-shell/StratigraphicShellRaymarch.slang
// (Policarpo, Oliveira, and Comba 2005, ACM SIGGRAPH I3D 2005, pp. 155-162; docs/credits.md).
[[nodiscard]] StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarchReference(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock,
    const StratigraphicShellRaymarchInput& queryInput) noexcept;

} // namespace derivean::render::stratigraphicShell
