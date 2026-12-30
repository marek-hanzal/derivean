#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::sparseSdf {

struct PreviousChartFrameBasis {
    glm::dvec3 eastAxis{1.0, 0.0, 0.0};
    glm::dvec3 upAxis{0.0, 1.0, 0.0};
    glm::dvec3 southAxis{0.0, 0.0, 1.0};
    bool valid = false;
};

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState);

// Evaluates strictly dirty toroidal strips (and scoped local-flow patch rectangles) in parallel via core::WorkQueue,
// performs zero-collapse staggered same-planet chart re-anchor & altitude-gated fine-ring freezing when progressive
// streaming is enabled, and populates compact 2D sub-span dirty upload ranges plus split solid/fluid/scrolled masks.
void updateColumnContextClipmapForObserver(
    ColumnContextClipmapState& clipmapState, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, core::WorkQueue* workQueue,
    bool forceFullRefresh, std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
    bool& liveDeltasChangedOut, bool localFlowPatchChanged = false, bool allowProgressiveStreaming = false,
    bool isSamePlanetChartReanchor = false, const PreviousChartFrameBasis& previousChartBasis = {});

} // namespace derivean::render::sparseSdf
