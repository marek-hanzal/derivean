#pragma once

#include "frame-arena/constant/FrameArenaConstants.hpp"

#include <cstddef>

namespace derivean::engine::frameArena {

// Configuration for one linear bump arena slab and its optional tracked heap fallback policy.
struct FrameArenaConfiguration {
    std::size_t capacityBytes = defaultMainThreadFrameArenaCapacityBytes;
    bool allowHeapFallbackOnOverflow = true;
};

} // namespace derivean::engine::frameArena
