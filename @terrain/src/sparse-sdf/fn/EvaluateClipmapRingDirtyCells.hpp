#pragma once

#include "sparse-sdf/schema/ClipmapDirtyChartRectangle.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::terrain::sparseSdf::detail {

void evaluateRingDirtyCells(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                            std::int32_t targetOriginX, std::int32_t targetOriginZ, bool fullRebuild,
                            bool ringWasUninitialized,
                            const std::array<ClipmapDirtyChartRectangle, 2U>& dirtyRectangles,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceRelief& relief,
                            const engine::surfaceExplorer::SurfaceRelief& reliefWithoutLocalFlow,
                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay,
                            double planetRadiusMeters, core::WorkQueue* workQueue,
                            std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut);

} // namespace derivean::terrain::sparseSdf::detail
