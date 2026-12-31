#pragma once

#include <cstdint>

namespace derivean::application::ui {

struct PerformanceRollingSummary {
    std::uint32_t sampleCount = 0U;
    double framesPerSecond = 0.0;
    double averageFrameTimeMilliseconds = 0.0;
    double ninetyNinthPercentileFrameTimeMilliseconds = 0.0;
    double averageCpuWorkMilliseconds = 0.0;
    double averageGpuEncodeMilliseconds = 0.0;
};

} // namespace derivean::application::ui
