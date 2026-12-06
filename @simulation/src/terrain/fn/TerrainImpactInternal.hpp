#pragma once

#include "impacts/type/Impacts.hpp"
#include "terrain/type/TerrainContext.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::terrain {

enum class WaterRegime : uint8_t { NoWater, AllWet, AllDry, ShorelineCrossing };

struct FootprintWaterStatus {
    WaterRegime regime{WaterRegime::NoWater};
    double minMarginM{std::numeric_limits<double>::infinity()}; // min depth (AllWet) or min clearance (AllDry)
    double singleScale{1.0};
};

struct ImpactFootprintScratch {
    std::vector<size_t> reaching;
    std::vector<int32_t> bfsQueue;
    std::vector<uint32_t> visitMark;
    uint32_t visitStamp{0};
    std::vector<uint32_t> touchMark;
    uint32_t touchStamp{0};
};

inline bool isActiveCrater(const impacts::ImpactCrater& c) {
    return c.freshness > 0.04 && c.radiusM > 10.0 && c.ejectaRadiusM > 10.0;
}

FootprintWaterStatus classifyCraterFootprint(const TerrainContext& ctx, const impacts::ImpactCrater& c,
                                             const impacts::CraterReliefBounds& bounds,
                                             double filterMeters, ImpactFootprintScratch& sc,
                                             std::vector<int32_t>& outTouchedCells);

bool footprintsOverlap(const impacts::ImpactCrater& a, double radA, const impacts::ImpactCrater& b, double radB);

} // namespace derivean::terrain
