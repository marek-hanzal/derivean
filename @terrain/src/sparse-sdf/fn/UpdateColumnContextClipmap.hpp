#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "sparse-sdf/schema/PreviousChartFrameBasis.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::terrain::sparseSdf {

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState);

// Evaluates strictly dirty toroidal strips (and scoped local-flow patch rectangles) in parallel via core::WorkQueue,
// performs zero-collapse staggered same-planet chart re-anchor & altitude-gated fine-ring freezing when progressive
// streaming is enabled, and populates compact 2D sub-span dirty upload ranges plus split solid/fluid/scrolled masks.
void updateColumnContextClipmapForObserver(ColumnContextClipmapState& clipmapState,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           double planetRadiusMeters, core::WorkQueue* workQueue, bool forceFullRefresh,
                                           std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
                                           bool localFlowPatchChanged = false, bool allowProgressiveStreaming = false,
                                           bool isSamePlanetChartReanchor = false,
                                           const PreviousChartFrameBasis& previousChartBasis = {});

} // namespace derivean::terrain::sparseSdf
