#include "motion-graph/fn/MotionBoundary.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include <cmath>

namespace derivean::simulation::motion {
namespace {
interval::IntervalInteger coordinateWords(const world::Integer& value) {
    const auto radix = world::powerOfTwo(64);
    return {static_cast<std::uint64_t>(value % radix), static_cast<std::uint64_t>(value / radix)};
}
} // namespace

double motionDuration(const time::ExactSeconds& duration) {
    return world::roundRatioToBinary64(numerator(duration), denominator(duration));
}

std::expected<interval::IntervalPosition, std::string> motionBoundary(const graph::CalculationContext& context,
                                                                      double retrySeconds) {
    const auto& duration = context.physicalInterval.durationSeconds;
    if (!(retrySeconds > 0 && retrySeconds < motionDuration(duration))) {
        return std::unexpected("A motion cut must strictly shorten the current interval");
    }
    // Preserve the law's binary64 time from the start of this occurrence, including an interior
    // impact. Adding that offset to a floating-point epoch would erase late Day Time contacts.
    const time::ExactSeconds offset{world::rationalCoordinate(retrySeconds)};
    const auto fraction = offset / duration;
    const auto bottom = denominator(fraction);
    if (boost::multiprecision::msb(bottom) >= 128) {
        return std::unexpected("Motion cut exceeds the local S02 coordinate range");
    }
    const interval::LocalCoordinate local{coordinateWords(numerator(fraction)), coordinateWords(bottom)};
    const auto position = interval::bindPosition(context.interval, local);
    if (!position) {
        return std::unexpected("Motion cut has no representable S02 root position");
    }
    return *position;
}
} // namespace derivean::simulation::motion
