#pragma once

#include "coast/constant/BedShareTable.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

// The share of the shallow-water bed friction a wind sea meets (coast/fn/Waves.cpp) as a function
// of the deep-water k0·h alone, read from its table: 1 in shallow water, none in deep water, nor
// for a NaN or a negative k0·h, which a sea of positive depth never has.
inline float bedShareOf(float deep) {
    if (!(deep >= 0 && deep <= BedShareReach)) return 0;
    const float at = std::sqrt(deep / BedShareReach) * float(BedShareSteps);
    const int k = std::min(int(at), BedShareSteps - 1);
    const float part = at - float(k);
    return BedShareTable[k] + part * (BedShareTable[k + 1] - BedShareTable[k]);
}

} // namespace derivean::sim
