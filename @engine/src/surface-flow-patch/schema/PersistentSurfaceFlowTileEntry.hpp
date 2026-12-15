#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Single world-anchored tile stored in PersistentSurfaceFlowStore with deterministic LRU ordering.
struct PersistentSurfaceFlowTileEntry {
    LocalSurfaceFlowPatch patch{};
    std::uint64_t lastAccessSequence = 0U;
};

} // namespace derivean::engine::surfaceFlowPatch
