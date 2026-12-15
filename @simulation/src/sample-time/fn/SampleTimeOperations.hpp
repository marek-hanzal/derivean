#pragma once

#include "interval/schema/Interval.hpp"
#include "sample-time/schema/PreparedSample.hpp"
#include "sample-time/schema/SampleTimeError.hpp"

#include <concepts>
#include <cstdint>
#include <expected>

namespace derivean::simulation::time {

[[nodiscard]] std::expected<SampleTime, SampleTimeError> deepTimeBoundary(std::uint64_t step,
                                                                          std::uint64_t stepCount) noexcept;
[[nodiscard]] std::expected<std::uint64_t, SampleTimeError> deepTimeTarget(const SampleTime& time,
                                                                           std::uint64_t steps) noexcept;

[[nodiscard]] std::expected<PreparedSample, SampleTimeError> prepareDeepTimeSample(const SampleTime& time) noexcept;
[[nodiscard]] std::expected<SampleTime, SampleTimeError> enterDayTime(const SampleTime& time) noexcept;
[[nodiscard]] std::expected<SampleTime, SampleTimeError> returnToDeepTime(const SampleTime& time) noexcept;
[[nodiscard]] std::expected<PreparedSample, SampleTimeError> prepareDayTimeSample(
    const SampleTime& time, const ExactSeconds& durationSeconds) noexcept;

void prepareDayTimeSample(const SampleTime&, std::floating_point auto) = delete;

[[nodiscard]] std::expected<void, SampleTimeError> validateSampleTime(const SampleTime& time) noexcept;
[[nodiscard]] std::expected<void, SampleTimeError> validatePreparedSample(const SampleTime& time,
                                                                          const PreparedSample& sample) noexcept;

[[nodiscard]] std::expected<PhysicalInterval, SampleTimeError> physicalInterval(const PhysicalInterval& sample,
                                                                                const interval::Interval& interval);

} // namespace derivean::simulation::time
