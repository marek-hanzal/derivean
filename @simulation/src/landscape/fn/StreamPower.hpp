#pragma once

#include "landscape/constant/StreamPowerTable.hpp"
#include "landscape/fn/Process.hpp"

#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::sim {

static_assert(StreamPowerTableExponent == StreamExponent, "rewrite the table with node tool/tables.mjs");

// Discharge to the stream-power exponent, Q^m, from the tables of its exponent and mantissa
// (landscape/constant/StreamPowerTable.hpp): within a few units in the last place of the exact
// power (test/Tables.cpp), and the same bits on every platform. Zero gives zero; negative,
// subnormal, infinite and NaN discharges, which a world never has, go to std::pow.
inline float streamPower(float discharge) {
    if (discharge == 0) return 0;
    const uint32_t bits = std::bit_cast<uint32_t>(discharge), biased = bits >> 23;
    if (biased == 0 || biased >= 255) return std::pow(discharge, float(StreamExponent));
    constexpr int FineBits = 23 - std::countr_zero(unsigned(StreamPowerSteps));
    const uint32_t fraction = bits & 0x7fffffu, k = fraction >> FineBits;
    const float part = float(fraction & ((1u << FineBits) - 1)) * (1.0f / float(1u << FineBits));
    const float low = StreamPowerMantissa[k], high = StreamPowerMantissa[k + 1];
    return StreamPowerScale[biased] * (low + part * (high - low));
}

// x^(1 − m) of a share x in [0, 1], as x / x^m.
inline float streamPowerRest(float share) { return share > 0 ? share / streamPower(share) : 0.0f; }

} // namespace derivean::sim
