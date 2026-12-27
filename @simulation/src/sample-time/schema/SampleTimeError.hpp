#pragma once

namespace derivean::simulation::time {
enum class SampleTimeError {
    InvalidStepCount,
    InvalidStep,
    InvalidAdvance,
    InvalidMode,
    InconsistentTime,
    DeepTimeComplete,
    InvalidDuration,
    InconsistentSample
};
} // namespace derivean::simulation::time
