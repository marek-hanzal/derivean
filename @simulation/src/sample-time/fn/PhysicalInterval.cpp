#include "interval/fn/ReadRootMapping.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

namespace derivean::simulation::time {
std::expected<PhysicalInterval, SampleTimeError> physicalInterval(const PhysicalInterval& sample,
                                                                  const interval::Interval& interval) {
    if (sample.beginSeconds < 0) {
        return std::unexpected(SampleTimeError::InconsistentTime);
    }
    if (sample.durationSeconds <= 0) {
        return std::unexpected(SampleTimeError::InvalidDuration);
    }
    const auto mapping = interval::readRootMapping(interval);
    if (!mapping) {
        return std::unexpected(SampleTimeError::MissingInterval);
    }
    // A unit width in [0, 1] covers the entire sample. For smaller intervals scale
    // the exact width directly, independently of the epoch or number of ancestors.
    if (mapping->width == 1) {
        return sample;
    }
    return PhysicalInterval{sample.beginSeconds + sample.durationSeconds * ExactSeconds{mapping->begin},
                            sample.durationSeconds * ExactSeconds{mapping->width}};
}
} // namespace derivean::simulation::time
