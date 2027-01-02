#pragma once

#include <cstdint>

namespace derivean::application::benchmark {

// Exact heap allocation counts captured during a single benchmark frame window.
struct FrameAllocationSnapshot {
    std::uint64_t operatorNewAllocationCount = 0U;
    std::uint64_t sdlMemoryAllocationCount = 0U;
    std::uint64_t allocatedByteCount = 0U;

    [[nodiscard]] constexpr std::uint64_t totalAllocationCount() const noexcept {
        return operatorNewAllocationCount + sdlMemoryAllocationCount;
    }
};

} // namespace derivean::application::benchmark
