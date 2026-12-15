#include "interval/fn/ReadRootMapping.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <cmath>

namespace derivean::simulation::time {

namespace {

[[nodiscard]] ExactSeconds scaleDurationByIntervalFraction(const ExactSeconds& duration,
                                                           interval::IntervalFraction fraction) noexcept {
    if (fraction.numerator == fraction.denominator) {
        return duration;
    }
    if (fraction.numerator.high == 0U && fraction.denominator.high == 0U) {
        return scaleExactSecondsByFraction(duration, fraction.numerator.low, fraction.denominator.low);
    }
    const double ratio = (static_cast<double>(fraction.numerator.high) * 18446744073709551616.0 +
                          static_cast<double>(fraction.numerator.low)) /
                         (static_cast<double>(fraction.denominator.high) * 18446744073709551616.0 +
                          static_cast<double>(fraction.denominator.low));
    const double scaled = duration.toDouble() * ratio;
    const auto whole = static_cast<std::int64_t>(std::floor(scaled));
    constexpr std::uint64_t nanoseconds = 1'000'000'000ULL;
    const auto fractionNanoseconds = static_cast<std::uint64_t>(
        std::llround((scaled - static_cast<double>(whole)) * static_cast<double>(nanoseconds)));
    return ExactSeconds::fromNormalized(whole, fractionNanoseconds, nanoseconds);
}

} // namespace

std::expected<PhysicalInterval, SampleTimeError> physicalInterval(const PhysicalInterval& sample,
                                                                  const interval::Interval& interval) {
    if (sample.beginSeconds < ExactSeconds{0}) {
        return std::unexpected(SampleTimeError::InconsistentTime);
    }
    if (sample.durationSeconds <= ExactSeconds{0}) {
        return std::unexpected(SampleTimeError::InvalidDuration);
    }
    const auto mapping = interval::readRootMapping(interval);
    if (!mapping) {
        return std::unexpected(SampleTimeError::MissingInterval);
    }
    if (mapping->width.numerator == mapping->width.denominator) {
        return sample;
    }
    return PhysicalInterval{
        sample.beginSeconds + scaleDurationByIntervalFraction(sample.durationSeconds, mapping->begin),
        scaleDurationByIntervalFraction(sample.durationSeconds, mapping->width),
    };
}

} // namespace derivean::simulation::time
