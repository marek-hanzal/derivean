#pragma once

namespace derivean::simulation::time {
enum class SampleTimeError {
    InvalidStepCount,
    InvalidStep,
    InvalidAdvance,
    InvalidMode,
    InconsistentTime,
    DeepTimeComplete,
    DeepTimeIncomplete,
    InvalidDuration,
    MissingInterval,
    InconsistentSample
};
} // namespace derivean::simulation::time
