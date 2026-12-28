#pragma once

#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedContinuum {

// Result of evaluating unobstructed multi-span air intervals [floor, ceiling] for WALK and FLY navigation.
// Never snaps an observer beneath an arch or overhang upward to highestSolidRoofElevationMeters.
struct MultiSpanAirClearanceResult {
    bool isInsideUnobstructedAirGap = false;
    bool isUnderOverhangOrArch = false;
    bool hasFloorBelow = false;
    bool hasCeilingAbove = false;
    double localFloorElevationMeters = 0.0;
    double localCeilingElevationMeters = std::numeric_limits<double>::infinity();
    double availableClearanceMeters = std::numeric_limits<double>::infinity();
    double highestSolidRoofElevationMeters = 0.0;
    std::uint32_t airIntervalIndex = 0U;
};

} // namespace derivean::engine::stratifiedContinuum
