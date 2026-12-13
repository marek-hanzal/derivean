#pragma once
#include "sample-time/schema/ExactSeconds.hpp"
#include <cstdint>

namespace derivean::simulation::time {
enum class TimeMode { DeepTime, DayTime };

// At stepCount, both modes can denote the same instant. Entering play changes only the mode.
struct SampleTime {
    TimeMode mode = TimeMode::DeepTime;
    std::uint64_t step = 0;
    std::uint64_t stepCount = 0;
    ExactSeconds elapsedSeconds;

    bool operator==(const SampleTime&) const = default;
};
} // namespace derivean::simulation::time
