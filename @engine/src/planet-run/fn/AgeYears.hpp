#pragma once
#include "chronology/constant/JulianTime.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <string>

namespace derivean::engine::planetRun {
using ExactYears = simulation::time::ExactSeconds;

[[nodiscard]] inline ExactYears ageYears(const simulation::time::SampleTime& time) {
    constexpr std::uint64_t secondsPerYear = simulation::chronology::secondsPerJulianYear;
    return time.elapsedSeconds / secondsPerYear;
}

[[nodiscard]] inline std::expected<ExactYears, std::string> ageYears(std::uint64_t step, std::uint64_t stepCount) {
    const auto boundary = simulation::time::deepTimeBoundary(step, stepCount);
    if (!boundary) {
        return std::unexpected(stepCount ? "Target step exceeds step count" : "Step count must be positive");
    }
    return ageYears(*boundary);
}
} // namespace derivean::engine::planetRun
