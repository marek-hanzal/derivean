#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <vector>

namespace derivean::render::sparseSdf {

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState);

// Evaluates strictly dirty toroidal strips (and scoped local-flow patch rectangles) in parallel via core::WorkQueue
// and populates compact dirty upload spans.
void updateColumnContextClipmapForObserver(ColumnContextClipmapState& clipmapState,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           double planetRadiusMeters, core::WorkQueue* workQueue, bool forceFullRefresh,
                                           std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
                                           bool& liveDeltasChangedOut, bool localFlowPatchChanged = false);

} // namespace derivean::render::sparseSdf
