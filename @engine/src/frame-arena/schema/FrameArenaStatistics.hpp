#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameArena {

// Telemetry snapshot for a single LinearBumpArena instance.
struct FrameArenaStatistics {
    std::size_t capacityBytes = 0U;
    std::size_t usedBytes = 0U;
    std::size_t peakUsedBytes = 0U;
    std::uint64_t allocationCount = 0U;
    std::uint64_t resetCount = 0U;
    std::uint64_t overflowFallbackCount = 0U;
    std::uint64_t overflowFallbackBytes = 0U;
    std::uint64_t generation = 0U;
};

} // namespace derivean::engine::frameArena
