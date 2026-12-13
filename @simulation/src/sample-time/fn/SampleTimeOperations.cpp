#include "sample-time/fn/SampleTimeOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include <limits>

namespace derivean::simulation::time {
namespace {
using Integer = boost::multiprecision::cpp_int;
using enum SampleTimeError;

// Scenario duration from PlanetGenerationTime.hpp, Julian units from the IAU (credits.md,
// Table 6, section 5.15). Convert the two exact integers separately before multiplying.
constexpr std::uint64_t years = chronology::planetGenerationYears;
constexpr std::uint64_t secondsPerYear = chronology::secondsPerJulianYear;
constexpr std::uint64_t maximumIndex = std::numeric_limits<std::uint64_t>::max();
static_assert(years == chronology::planetGenerationYears && secondsPerYear == chronology::secondsPerJulianYear);
static_assert(years > 0 && secondsPerYear > 0 && years <= maximumIndex / secondsPerYear);
constexpr std::uint64_t deepTimeSeconds = years * secondsPerYear;

SampleTime boundary(std::uint64_t step, std::uint64_t stepCount) {
    return {TimeMode::DeepTime, step, stepCount, ExactSeconds{Integer{step} * deepTimeSeconds, stepCount}};
}

std::expected<void, SampleTimeError> requireMode(const SampleTime& time, TimeMode required) {
    if (time.mode != required) {
        return std::unexpected(InvalidMode);
    }
    return validateSampleTime(time);
}
} // namespace

std::expected<SampleTime, SampleTimeError> deepTimeBoundary(const Integer& step, const Integer& stepCount) {
    if (stepCount <= 0 || stepCount > maximumIndex) {
        return std::unexpected(InvalidStepCount);
    }
    if (step < 0 || step > stepCount) {
        return std::unexpected(InvalidStep);
    }
    return boundary(static_cast<std::uint64_t>(step), static_cast<std::uint64_t>(stepCount));
}

std::expected<void, SampleTimeError> validateSampleTime(const SampleTime& time) {
    if (!time.stepCount) {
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
        if (time.step != time.stepCount || time.elapsedSeconds < deepTimeSeconds) {
            return std::unexpected(InconsistentTime);
        }
    } else {
        return std::unexpected(InvalidMode);
    }
    return {};
}

std::expected<std::uint64_t, SampleTimeError> deepTimeTarget(const SampleTime& time, const Integer& steps) {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (steps < 0) {
        return std::unexpected(InvalidAdvance);
    }
    if (steps >= time.stepCount - time.step) {
        return time.stepCount;
    }
    return time.step + static_cast<std::uint64_t>(steps);
}

std::expected<PreparedSample, SampleTimeError> prepareDeepTimeSample(const SampleTime& time) {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (time.step == time.stepCount) {
        return std::unexpected(DeepTimeComplete);
    }
    return PreparedSample{{time.elapsedSeconds, ExactSeconds{deepTimeSeconds, time.stepCount}},
                          boundary(time.step + 1, time.stepCount)};
}

std::expected<SampleTime, SampleTimeError> enterDayTime(const SampleTime& time) {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (time.step != time.stepCount) {
        return std::unexpected(DeepTimeIncomplete);
    }
    return SampleTime{TimeMode::DayTime, time.step, time.stepCount, time.elapsedSeconds};
}

std::expected<PreparedSample, SampleTimeError> prepareDayTimeSample(const SampleTime& time,
                                                                    const ExactSeconds& durationSeconds) {
    if (const auto valid = requireMode(time, TimeMode::DayTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (durationSeconds <= 0) {
        return std::unexpected(InvalidDuration);
    }
    return PreparedSample{{time.elapsedSeconds, durationSeconds},
                          {time.mode, time.step, time.stepCount, time.elapsedSeconds + durationSeconds}};
}

std::expected<void, SampleTimeError> validatePreparedSample(const SampleTime& time, const PreparedSample& sample) {
    const auto expected = time.mode == TimeMode::DeepTime ? prepareDeepTimeSample(time)
                                                          : prepareDayTimeSample(time, sample.physical.durationSeconds);
    if (!expected) {
        return std::unexpected(expected.error());
    }
    if (*expected != sample) {
        return std::unexpected(InconsistentSample);
    }
    return {};
}
} // namespace derivean::simulation::time
