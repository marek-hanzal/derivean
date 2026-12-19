#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-run/schema/StepInput.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <expected>
#include <string>

namespace derivean::engine::planetRun {

using ExactYears = simulation::time::ExactSeconds;

[[nodiscard]] inline ExactYears ageYears(const simulation::time::SampleTime& time) noexcept {
    if (time.mode == simulation::time::TimeMode::DeepTime && time.stepCount > 0U) {
        return ExactYears::fromProductRatio(time.step, simulation::chronology::planetGenerationYears, time.stepCount);
    }
    constexpr std::uint64_t secondsPerYear = simulation::chronology::secondsPerJulianYear;
    return time.elapsedSeconds / secondsPerYear;
}

[[nodiscard]] inline std::expected<ExactYears, std::string> ageYears(StepInput step, StepInput stepCount) {
    if (stepCount.negative || stepCount.value == 0U) {
        return std::unexpected("Step count must be a positive 64-bit integer");
    }
    if (step.negative || step.value > stepCount.value) {
        return std::unexpected("Target step must lie between zero and the step count");
    }
    const auto boundary = simulation::time::deepTimeBoundary(step.value, stepCount.value);
    if (!boundary) {
        return std::unexpected("Invalid Deep Time boundary");
    }
    return ageYears(*boundary);
}

} // namespace derivean::engine::planetRun
