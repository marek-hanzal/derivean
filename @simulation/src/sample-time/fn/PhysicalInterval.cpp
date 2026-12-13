#include "interval/fn/Intervals.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

namespace derivean::simulation::time {
namespace {
boost::multiprecision::cpp_int expand(interval::IntervalInteger value) {
    return (boost::multiprecision::cpp_int{value.upper} << 64) + value.lower;
}

ExactSeconds offset(const ExactSeconds& durationSeconds, interval::LocalCoordinate coordinate) {
    return durationSeconds * expand(coordinate.numerator) / expand(coordinate.denominator);
}
} // namespace

std::expected<PhysicalInterval, SampleTimeError> physicalInterval(const PhysicalInterval& sample,
                                                                  const interval::Interval& interval) {
    if (sample.beginSeconds < 0) {
        return std::unexpected(SampleTimeError::InconsistentTime);
    }
    if (sample.durationSeconds <= 0) {
        return std::unexpected(SampleTimeError::InvalidDuration);
    }
    const auto bounds = interval::intervalBounds(interval);
    if (!bounds) {
        return std::unexpected(SampleTimeError::MissingInterval);
    }
    if (!bounds->parent) {
        return sample;
    }
    // Both endpoints already passed S02's root precision check. Subtract exact offsets in the
    // sample so their spacing is independent of the global epoch and of nesting depth.
    const auto begin = interval::positionIdentity({interval, {0, 1}});
    const auto end = interval::positionIdentity({interval, {1, 1}});
    if (!begin || !end) {
        return std::unexpected(SampleTimeError::InconsistentSample);
    }
    const auto beginOffset = offset(sample.durationSeconds, begin->coordinate);
    return PhysicalInterval{sample.beginSeconds + beginOffset,
                            offset(sample.durationSeconds, end->coordinate) - beginOffset};
}
} // namespace derivean::simulation::time
