#pragma once

#include "breakline-meshlets/schema/BreaklineMeshletCompileOptions.hpp"
#include "breakline-meshlets/schema/ExtractedTileBreaklines.hpp"
#include "breakline-meshlets/schema/StratifiedReliefTileInput.hpp"

namespace derivean::engine::breaklineMeshlets {

// Extract explicit relief discontinuity breaklines (shear-discontinuity crests and toes, steep bench crowns and toes,
// drainage talwegs, and sharp ridge crests) and safely align interior grid nodes onto oblique breakline segments.
[[nodiscard]] ExtractedTileBreaklines extractReliefBreaklines(const StratifiedReliefTileInput& tileInput,
                                                              const BreaklineMeshletCompileOptions& compileOptions);

} // namespace derivean::engine::breaklineMeshlets
