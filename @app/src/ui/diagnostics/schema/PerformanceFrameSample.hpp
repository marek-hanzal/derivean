#pragma once

namespace derivean::application::ui {

struct PerformanceFrameSample {
    double frameTimeMilliseconds = 0.0;
    double cpuWorkMilliseconds = 0.0;
    double gpuEncodeMilliseconds = 0.0;
};

} // namespace derivean::application::ui
