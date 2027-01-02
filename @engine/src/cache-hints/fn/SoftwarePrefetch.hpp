#pragma once

// Engine-layer cache-hints facade re-exporting portable software prefetch primitives from @simulation without
// duplicating platform intrinsic branches (preserving the strict @simulation <- @engine dependency stack).
#include "scratch-memory/fn/SoftwarePrefetch.hpp"

namespace derivean::engine::cacheHints {

using derivean::simulation::scratchMemory::prefetchIndexedElementsLowLocality;
using derivean::simulation::scratchMemory::prefetchIndexedRowLookaheadLowLocality;
using derivean::simulation::scratchMemory::prefetchReadHighLocality;
using derivean::simulation::scratchMemory::prefetchReadLowLocality;
using derivean::simulation::scratchMemory::prefetchWrite;
using derivean::simulation::scratchMemory::prefetchWriteLowLocality;

} // namespace derivean::engine::cacheHints
