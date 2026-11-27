#pragma once

#include "core/constant/TanhTable.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

// tanh from its table (core/constant/TanhTable.hpp) by cubic Hermite interpolation, whose slopes
// 1 − tanh² come from the stored values: within a few units in the last place of the exact tanh
// (test/Tables.cpp), and the same bits on every platform. Within the first step, below 0.02, it
// can fall by one unit in the last place as x grows; elsewhere it never falls, and it never passes 1.
inline float tanhOf(float x) {
    const float far = std::abs(x);
    if (!(far < TanhReach)) return far >= TanhReach ? std::copysign(1.0f, x) : x;
    constexpr float Step = TanhReach / float(TanhSteps);
    const float at = far * (float(TanhSteps) / TanhReach);
    const int k = std::min(int(at), TanhSteps - 1);
    const float s = at - float(k), low = TanhTable[k], high = TanhTable[k + 1];
    const float slopeLow = (1.0f - low * low) * Step, slopeHigh = (1.0f - high * high) * Step;
    const float c2 = 3.0f * (high - low) - 2.0f * slopeLow - slopeHigh, c3 = 2.0f * (low - high) + slopeLow + slopeHigh;
    return std::copysign(low + s * (slopeLow + s * (c2 + s * c3)), x);
}

} // namespace derivean::sim
