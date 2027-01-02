#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstdint>
#include <stop_token>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {
struct UnifiedAuthoritativeElevationSampler;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::engine::surfaceFlowPatch {

// Populates patch.neighborhoodBaseOverlay with authoritative planetary surface samples across the 128 x 128
// neighborhood snapshot window around patch, reusing columnCache and sharedElevationSampler when provided and
// dispatching disjoint row strips deterministically across workQueue when non-null.
bool populateNeighborhoodBaseOverlay(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot, AuthoritativeFlowColumnCache& columnCache,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler = nullptr,
    core::WorkQueue* workQueue = nullptr, std::stop_token cancellation = {});

} // namespace derivean::engine::surfaceFlowPatch
