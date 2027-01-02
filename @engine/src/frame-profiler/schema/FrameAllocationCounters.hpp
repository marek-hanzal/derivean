#pragma once

#include <cstdint>

namespace derivean::engine::frameProfiler {

// Cumulative monotonic process-wide heap allocation counters captured via lock-free 128-byte-striped atomics.
struct FrameAllocationCounters {
    std::uint64_t operatorNewAllocationCount = 0U;
    std::uint64_t externalAllocationCount = 0U;
    std::uint64_t allocatedByteCount = 0U;

    [[nodiscard]] constexpr std::uint64_t totalAllocationCount() const noexcept {
        return operatorNewAllocationCount + externalAllocationCount;
    }

    [[nodiscard]] constexpr FrameAllocationCounters deltaSince(const FrameAllocationCounters& baseline) const noexcept {
        return FrameAllocationCounters{
            .operatorNewAllocationCount = operatorNewAllocationCount >= baseline.operatorNewAllocationCount
                                              ? (operatorNewAllocationCount - baseline.operatorNewAllocationCount)
                                              : 0U,
            .externalAllocationCount = externalAllocationCount >= baseline.externalAllocationCount
                                           ? (externalAllocationCount - baseline.externalAllocationCount)
                                           : 0U,
            .allocatedByteCount = allocatedByteCount >= baseline.allocatedByteCount
                                      ? (allocatedByteCount - baseline.allocatedByteCount)
                                      : 0U,
        };
    }
};

} // namespace derivean::engine::frameProfiler
