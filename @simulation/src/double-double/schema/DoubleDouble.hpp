#pragma once

namespace derivean::simulation::doubleDouble {

// Non-overlapping IEEE 754 binary64 double-word number representing highPart + lowPart
// with 106-bit effective significand (~32 decimal digits) for deep-epoch orbital and
// tidal spin phase evaluation (Dekker 1971; Knuth 1997; Joldes, Muller & Popescu 2017).
struct DoubleDoubleValue {
    double highPart = 0.0;
    double lowPart = 0.0;
};

} // namespace derivean::simulation::doubleDouble
