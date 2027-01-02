#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameArena {

// Process-wide telemetry aggregated across all live thread-local arenas of one lifetime class.
struct AggregatedFrameArenaStatistics {
    std::size_t registeredThreadArenaCount = 0U;
    std::size_t totalCapacityBytes = 0U;
    std::size_t totalUsedBytes = 0U;
    std::size_t totalPeakUsedBytes = 0U;
    std::uint64_t totalAllocationCount = 0U;
    std::uint64_t totalResetCount = 0U;
    std::uint64_t totalOverflowFallbackCount = 0U;
    std::uint64_t totalOverflowFallbackBytes = 0U;
};

} // namespace derivean::engine::frameArena
