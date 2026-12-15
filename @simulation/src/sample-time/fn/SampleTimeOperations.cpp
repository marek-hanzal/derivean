#include "sample-time/fn/SampleTimeOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <limits>
#include <numeric>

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

[[nodiscard]] bool isNormalizedExactSeconds(const ExactSeconds& value) noexcept {
    if (value.fractionalDenominator == 0U || value.fractionalNumerator >= value.fractionalDenominator) {
        return false;
    }
    if (value.fractionalNumerator == 0U) {
        return value.fractionalDenominator == 1U;
    }
    return std::gcd(value.fractionalNumerator, value.fractionalDenominator) == 1U;
}

[[nodiscard]] bool wouldExceedMaximumSeconds(const ExactSeconds& base, const ExactSeconds& delta) noexcept {
    constexpr std::int64_t maximumWhole = std::numeric_limits<std::int64_t>::max();
    if (delta.wholeSeconds < 0) {
        return true;
    }
    if (base.wholeSeconds > maximumWhole - delta.wholeSeconds) {
        return true;
    }
    if (base.wholeSeconds == maximumWhole - delta.wholeSeconds &&
        (base.fractionalNumerator > 0U || delta.fractionalNumerator > 0U)) {
        const auto left = multiplyUnsigned64(base.fractionalNumerator, delta.fractionalDenominator);
        const auto right = multiplyUnsigned64(delta.fractionalNumerator, base.fractionalDenominator);
        const auto denominator = multiplyUnsigned64(base.fractionalDenominator, delta.fractionalDenominator);
        if (subtractUnsigned128(denominator, left) <= right) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] std::expected<void, SampleTimeError> requireMode(const SampleTime& time, TimeMode required) noexcept {
    if (time.mode != required) {
        return std::unexpected(InvalidMode);
    }
    return validateSampleTime(time);
}

[[nodiscard]] std::uint64_t findDeepTimeStepForElapsedSeconds(std::uint64_t lowerStep, std::uint64_t stepCount,
                                                              const ExactSeconds& elapsedSeconds) noexcept {
    if (elapsedSeconds >= ExactSeconds{deepTimeSeconds}) {
        return stepCount;
    }
    std::uint64_t low = lowerStep;
    std::uint64_t high = stepCount;
    while (high - low > 1U) {
        const std::uint64_t middle = low + (high - low) / 2U;
        if (boundary(middle, stepCount).elapsedSeconds <= elapsedSeconds) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return low;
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
    if (!isNormalizedExactSeconds(time.elapsedSeconds)) {
        return std::unexpected(InconsistentTime);
    }
    const ExactSeconds stepStart = boundary(time.step, time.stepCount).elapsedSeconds;
    if (time.mode == TimeMode::DeepTime) {
        if (time.elapsedSeconds < stepStart) {
            return std::unexpected(InconsistentTime);
        }
        if (time.step < time.stepCount &&
            time.elapsedSeconds >= boundary(time.step + 1U, time.stepCount).elapsedSeconds) {
            return std::unexpected(InconsistentTime);
        }
    } else if (time.mode == TimeMode::DayTime) {
        if (time.elapsedSeconds < stepStart) {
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
    const ExactSeconds durationSeconds = time.elapsedSeconds == boundary(time.step, time.stepCount).elapsedSeconds
                                             ? ExactSeconds{deepTimeSeconds, time.stepCount}
                                             : next.elapsedSeconds - time.elapsedSeconds;
    if (durationSeconds <= ExactSeconds{0}) {
        return std::unexpected(InvalidDuration);
    }
    return PreparedSample{{time.elapsedSeconds, durationSeconds}, next};
}

std::expected<SampleTime, SampleTimeError> enterDayTime(const SampleTime& time) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DeepTime); !valid) {
        return std::unexpected(valid.error());
    }
    return SampleTime{TimeMode::DayTime, time.step, time.stepCount, time.elapsedSeconds};
}

std::expected<SampleTime, SampleTimeError> returnToDeepTime(const SampleTime& time) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DayTime); !valid) {
        return std::unexpected(valid.error());
    }
    const std::uint64_t resolvedStep =
        findDeepTimeStepForElapsedSeconds(time.step, time.stepCount, time.elapsedSeconds);
    return SampleTime{TimeMode::DeepTime, resolvedStep, time.stepCount, time.elapsedSeconds};
}

std::expected<PreparedSample, SampleTimeError> prepareDayTimeSample(const SampleTime& time,
                                                                    const ExactSeconds& durationSeconds) noexcept {
    if (const auto valid = requireMode(time, TimeMode::DayTime); !valid) {
        return std::unexpected(valid.error());
    }
    if (!isNormalizedExactSeconds(durationSeconds) || durationSeconds <= ExactSeconds{0} ||
        wouldExceedMaximumSeconds(time.elapsedSeconds, durationSeconds)) {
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
