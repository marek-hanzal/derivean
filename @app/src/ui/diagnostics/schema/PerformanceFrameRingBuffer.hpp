#pragma once

#include "ui/diagnostics/constant/PerformanceOverlayConstants.hpp"
#include "ui/diagnostics/schema/PerformanceFrameSample.hpp"

#include <array>
#include <cstddef>

namespace derivean::application::ui {

struct PerformanceFrameRingBuffer {
    std::array<PerformanceFrameSample, performanceOverlaySampleCapacity> samples{};
    std::size_t nextWriteIndex = 0U;
    std::size_t sampleCount = 0U;
};

} // namespace derivean::application::ui
