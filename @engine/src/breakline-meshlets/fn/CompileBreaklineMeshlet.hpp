#pragma once

#include "breakline-meshlets/schema/BreaklineAlignedMeshlet.hpp"
#include "breakline-meshlets/schema/BreaklineMeshletCompileOptions.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "breakline-meshlets/schema/StratifiedReliefTileInput.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Sanitize, normalize cleavage axes, clamp recession depth bounds, and sort horizons ascending in elevation inside a
// GPU-aligned CompiledStratigraphicShellBlock.
[[nodiscard]] CompiledStratigraphicShellBlock sanitizeCompiledStratigraphicShellBlock(
    const CompiledStratigraphicShellBlock& rawBlock) noexcept;

// Compile one 16 m stratified relief tile into a watertight Band B breakline-aligned adaptive meshlet with Garland and
// Heckbert (1997) QEM simplification and packed CompiledStratigraphicShellBlock metadata.
[[nodiscard]] BreaklineAlignedMeshlet compileBreaklineAlignedMeshlet(
    const StratifiedReliefTileInput& tileInput, const BreaklineMeshletCompileOptions& compileOptions = {});

// Compile a batch of Band B meshlets in parallel on core::WorkQueue with exact 1T == 4T bitwise determinism.
[[nodiscard]] std::vector<BreaklineAlignedMeshlet> compileBreaklineAlignedMeshletBatch(
    const std::vector<StratifiedReliefTileInput>& tileInputs,
    const std::vector<BreaklineMeshletCompileOptions>& compileOptionsList, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::breaklineMeshlets
