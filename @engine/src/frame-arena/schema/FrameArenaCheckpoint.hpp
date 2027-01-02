#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameArena {

// Generation-stamped linear arena watermark allowing O(1) LIFO scope rewinds without crossing frame resets.
struct FrameArenaCheckpoint {
    std::size_t offsetBytes = 0U;
    std::uint64_t generation = 0U;
};

} // namespace derivean::engine::frameArena
