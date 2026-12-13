#pragma once

namespace derivean::simulation::interval {
enum class IntervalError {
    MissingInterval,
    ZeroPartCount,
    InvalidPartIndex,
    ZeroDenominator,
    CoordinateOutsideInterval,
    EmptyOrReversedInterval,
    UnrelatedRoots,
    OutsideTarget,
    RangeExhausted
};
} // namespace derivean::simulation::interval
