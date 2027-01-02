#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameAllocationCounters.hpp"

#include <cstddef>

namespace derivean::engine::frameProfiler {

#if DERIVEAN_ENABLE_FRAME_PROFILER

// Reference-counted lock-free gate activating process-wide operator new and external allocation counting during a
// frame.
void beginAllocationTrackingScope() noexcept;
void endAllocationTrackingScope() noexcept;

// Records a heap allocation originating outside C++ operator new (for example, SDL_SetMemoryFunctions callbacks).
void recordExternalHeapAllocation(std::size_t requestedBytes) noexcept;

// Sums all 128-byte-isolated allocation counter stripes into a monotonic process-wide counter snapshot.
[[nodiscard]] FrameAllocationCounters readCumulativeHeapAllocationCounters() noexcept;

// Reports whether global C++ operator new interception is active in the current build configuration.
[[nodiscard]] bool isOperatorNewInterceptionActive() noexcept;

#else

inline void beginAllocationTrackingScope() noexcept {
}

inline void endAllocationTrackingScope() noexcept {
}

inline void recordExternalHeapAllocation(std::size_t) noexcept {
}

[[nodiscard]] inline FrameAllocationCounters readCumulativeHeapAllocationCounters() noexcept {
    return {};
}

[[nodiscard]] inline bool isOperatorNewInterceptionActive() noexcept {
    return false;
}

#endif

} // namespace derivean::engine::frameProfiler
