#pragma once

#include <cstdint>

namespace derivean::application {

struct GenerationBenchmarkMetrics {
    double lastStepWallMilliseconds = 0.0;
    double cumulativeGenerationWallMilliseconds = 0.0;
    std::uint64_t completedStepCount = 0U;
};

} // namespace derivean::application
