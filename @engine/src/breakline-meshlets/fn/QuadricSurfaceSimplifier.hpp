#pragma once

#include "breakline-meshlets/schema/BreaklineMeshletCompileOptions.hpp"
#include "breakline-meshlets/schema/SimplificationMeshState.hpp"

namespace derivean::engine::breaklineMeshlets {

// Perform deterministic Garland and Heckbert (1997, sections 3-5) quadric-error-metric edge contractions while strictly
// pinning border edges (zero cracks / zero T-junctions) and preserving aligned relief breaklines.
void simplifyBreaklineMeshState(SimplificationMeshState& meshState,
                                const BreaklineMeshletCompileOptions& compileOptions);

} // namespace derivean::engine::breaklineMeshlets
