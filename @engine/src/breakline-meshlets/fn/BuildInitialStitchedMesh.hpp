#pragma once

#include "breakline-meshlets/schema/BreaklineMeshletCompileOptions.hpp"
#include "breakline-meshlets/schema/ExtractedTileBreaklines.hpp"
#include "breakline-meshlets/schema/SimplificationMeshState.hpp"
#include "breakline-meshlets/schema/StratifiedReliefTileInput.hpp"

namespace derivean::engine::breaklineMeshlets {

// Build the initial watertight, breakline-aligned, zero-T-junction triangle mesh into a reusable
// SimplificationMeshState.
void buildInitialStitchedMeshInto(const StratifiedReliefTileInput& tileInput,
                                  const ExtractedTileBreaklines& extractedBreaklines,
                                  const BreaklineMeshletCompileOptions& compileOptions,
                                  SimplificationMeshState& meshStateOut);

// Build the initial watertight, breakline-aligned, zero-T-junction triangle mesh with conformal coarse-neighbor border
// ribbons and initialize Garland and Heckbert (1997, sections 4-5) face, boundary, and crease error quadrics.
[[nodiscard]] SimplificationMeshState buildInitialStitchedMesh(const StratifiedReliefTileInput& tileInput,
                                                               const ExtractedTileBreaklines& extractedBreaklines,
                                                               const BreaklineMeshletCompileOptions& compileOptions);

} // namespace derivean::engine::breaklineMeshlets
