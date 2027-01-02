#pragma once

#include "performance-benchmark/schema/FrameAllocationSnapshot.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::application::benchmark {

// Raw per-frame timing, draw-call, and heap-allocation sample recorded on the deterministic benchmark route.
struct BenchmarkFrameSample {
    double cpuMilliseconds = 0.0;
    double cpuEncodeMilliseconds = 0.0;
    double gpuMilliseconds = 0.0;
    std::uint32_t drawCallCount = 0U;
    FrameAllocationSnapshot allocations{};
    std::size_t segmentIndex = 0U;
};

} // namespace derivean::application::benchmark
