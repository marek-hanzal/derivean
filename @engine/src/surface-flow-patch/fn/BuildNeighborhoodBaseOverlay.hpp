#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstdint>
#include <map>

namespace derivean::engine::surfaceFlowPatch {

// Populates patch.neighborhoodBaseOverlay with authoritative planetary surface samples across the
// 128 x 128 neighborhood snapshot window around patch, reusing columnCache to avoid redundant reads.
bool populateNeighborhoodBaseOverlay(LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
                                     std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache);

} // namespace derivean::engine::surfaceFlowPatch
