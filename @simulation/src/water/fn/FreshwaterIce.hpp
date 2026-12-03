#pragma once

#include "water/type/FreshwaterIce.hpp"

namespace derivean::water {

// Computes freshwater lake/river ice cover, Stefan-law thickness, and safe walking bearing from
// live air temperature, seasonal climate baseline, river discharge/speed, depth, and salinity.
FreshwaterIce freshwaterIceState(
    double airTempC,
    double meanClimateTempC,
    double riverDischargeM3Yr,
    double waterDepthM,
    bool salinePool = false,
    double flowSpeedMs = -1.0);

} // namespace derivean::water
