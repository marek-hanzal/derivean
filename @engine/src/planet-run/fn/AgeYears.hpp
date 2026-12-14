#pragma once
#include "chronology/constant/JulianTime.hpp"
#include "planet-run/schema/StepInput.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <string>

namespace derivean::engine::planetRun {
using ExactYears = simulation::time::ExactSeconds;

[[nodiscard]] inline ExactYears ageYears(const simulation::time::SampleTime& time) {
    constexpr std::uint64_t secondsPerYear = simulation::chronology::secondsPerJulianYear;
    return time.elapsedSeconds / secondsPerYear;
}

[[nodiscard]] inline std::expected<ExactYears, std::string> ageYears(const StepInput& step,
                                                                     const StepInput& stepCount) {
    const auto boundary = simulation::time::deepTimeBoundary(step.value, stepCount.value);
    if (!boundary) {
        if (boundary.error() == simulation::time::SampleTimeError::InvalidStepCount) {
            return std::unexpected("Step count must be a positive 64-bit integer");
        }
        return std::unexpected("Target step must lie between zero and the step count");
    }
    return ageYears(*boundary);
}
} // namespace derivean::engine::planetRun
