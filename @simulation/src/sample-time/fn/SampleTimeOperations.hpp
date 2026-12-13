#pragma once
#include "interval/schema/Interval.hpp"
#include "sample-time/schema/PreparedSample.hpp"
#include "sample-time/schema/SampleTimeError.hpp"
#include <concepts>
#include <expected>

namespace derivean::simulation::time {
// Check external integers before narrowing them to the stored unsigned indices.
[[nodiscard]] std::expected<SampleTime, SampleTimeError> deepTimeBoundary(
    const boost::multiprecision::cpp_int& step, const boost::multiprecision::cpp_int& stepCount);
[[nodiscard]] std::expected<std::uint64_t, SampleTimeError> deepTimeTarget(const SampleTime& time,
                                                                           const boost::multiprecision::cpp_int& steps);

[[nodiscard]] std::expected<PreparedSample, SampleTimeError> prepareDeepTimeSample(const SampleTime& time);
[[nodiscard]] std::expected<SampleTime, SampleTimeError> enterDayTime(const SampleTime& time);
[[nodiscard]] std::expected<PreparedSample, SampleTimeError> prepareDayTimeSample(const SampleTime& time,
                                                                                  const ExactSeconds& durationSeconds);

// A binary floating-point expression such as 1.0 / 3 has already lost the requested fraction.
// Use integer seconds or supply the fraction explicitly as ExactSeconds{1, 3}.
void prepareDayTimeSample(const SampleTime&, std::floating_point auto) = delete;

[[nodiscard]] std::expected<void, SampleTimeError> validateSampleTime(const SampleTime& time);
[[nodiscard]] std::expected<void, SampleTimeError> validatePreparedSample(const SampleTime& time,
                                                                          const PreparedSample& sample);

// The supplied physical interval covers the entire sample root, even for nested occurrences.
[[nodiscard]] std::expected<PhysicalInterval, SampleTimeError> physicalInterval(const PhysicalInterval& sample,
                                                                                const interval::Interval& interval);
} // namespace derivean::simulation::time
