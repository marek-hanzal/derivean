#include "sample-time/fn/SampleTimeOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <limits>

namespace derivean::simulation::time {
namespace {

using enum SampleTimeError;

constexpr std::uint64_t years = chronology::planetGenerationYears;
constexpr std::uint64_t secondsPerYear = chronology::secondsPerJulianYear;
constexpr std::uint64_t maximumIndex = std::numeric_limits<std::uint64_t>::max();
static_assert(years > 0U && secondsPerYear > 0U && years <= maximumIndex / secondsPerYear);
constexpr std::uint64_t deepTimeSeconds = years * secondsPerYear;

[[nodiscard]] SampleTime boundary(std::uint64_t step, std::uint64_t stepCount) noexcept {
    return {TimeMode::DeepTime, step, stepCount, ExactSeconds::fromProductRatio(step, deepTimeSeconds, stepCount)};
}

[[nodiscard]] std::expected<void, SampleTimeError> requireMode(const SampleTime& time, TimeMode required) noexcept {
    if (time.mode != required) {
        return std::unexpected(InvalidMode);
    }
    return validateSampleTime(time);
}

} // namespace

std::expected<SampleTime, SampleTimeError> deepTimeBoundary(std::uint64_t step, std::uint64_t stepCount) noexcept {
    if (stepCount == 0U) {
        return std::unexpected(InvalidStepCount);
    }
    if (step > stepCount) {
        return std::unexpected(InvalidStep);
    }
    return boundary(step, stepCount);
}

std::expected<void, SampleTimeError> validateSampleTime(const SampleTime& time) noexcept {
    if (time.stepCount == 0U) {
        return std::unexpected(InvalidStepCount);
    }
    if (time.step > time.stepCount) {
        return std::unexpected(InvalidStep);
    }
    if (time.mode == TimeMode::DeepTime) {
        if (time.elapsedSeconds != boundary(time.step, time.stepCount).elapsedSeconds) {
            return std::unexpected(InconsistentTime);
        }
    } else if (time.mode == TimeMode::DayTime) {
        if (time.step != time.stepCount || time.elapsedSeconds < ExactSeconds{deepTimeSeconds}) {
            return std::unexpected(InconsistentTime);
        }
    } else {
        return std::unexpected(InvalidMode);
    }
    return {};
}

std::expected<std::uint64_t, SampleTimeError> deepTimeTarget(const SampleTime& time, std::uint64_t steps) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (steps >= time.stepCount - time.step) {
        return time.stepCount;
    }
    return time.step + steps;
}

std::expected<PreparedSample, SampleTimeError> prepareDeepTimeSample(const SampleTime& time) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (time.step == time.stepCount) {
        return std::unexpected(DeepTimeComplete);
    }
    const SampleTime next = boundary(time.step + 1U, time.stepCount);
    return PreparedSample{{time.elapsedSeconds, ExactSeconds{deepTimeSeconds, time.stepCount}}, next};
}

std::expected<SampleTime, SampleTimeError> enterDayTime(const SampleTime& time) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (time.step != time.stepCount) {
        return std::unexpected(DeepTimeIncomplete);
    }
    return SampleTime{TimeMode::DayTime, time.step, time.stepCount, time.elapsedSeconds};
}

std::expected<PreparedSample, SampleTimeError> prepareDayTimeSample(const SampleTime& time,
                                                                    const ExactSeconds& durationSeconds) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DayTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (durationSeconds <= ExactSeconds{0}) {
        return std::unexpected(InvalidDuration);
    }
    return PreparedSample{{time.elapsedSeconds, durationSeconds},
                          {time.mode, time.step, time.stepCount, time.elapsedSeconds + durationSeconds}};
}

std::expected<void, SampleTimeError> validatePreparedSample(const SampleTime& time,
                                                            const PreparedSample& sample) noexcept {
    const auto expected = time.mode == TimeMode::DeepTime ? prepareDeepTimeSample(time)
                                                          : prepareDayTimeSample(time, sample.physical.durationSeconds);
    if (!expected) {
        return std::unexpected(expected.error());
    }
    if (sample != *expected) {
        return std::unexpected(InconsistentSample);
    }
    return {};
}

} // namespace derivean::simulation::time
