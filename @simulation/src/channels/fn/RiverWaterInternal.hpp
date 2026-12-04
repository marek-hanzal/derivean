#pragma once

#include "channels/fn/RiverWater.hpp"
#include "geometry/type/Vec3.hpp"
#include "hydrology/fn/RiverSection.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::channels::detail {

struct BankSide {
    int32_t face{-1};
    uint8_t bankCorner{};
    double runM{}, riseM{}, areaM2{};
};

struct RiverReach {
    std::array<BankSide, 2> banks;
    hydrology::RiverSection section;
    hydrology::RiverSectionFlow water;
    geometry::Vec3 axis;
    double lengthM{};
    double quadratic{}, cubic{};
    int32_t channel{-1};
    std::array<double, 2> uncutRiseM{};
};

inline double reachVolume(const RiverReach& reach, double depth) {
    return depth * depth * (reach.quadratic + depth * reach.cubic);
}

bool fitsReach(const RiverReach& reach, hydrology::RiverSectionFlow water, double volume, double seconds);
std::vector<RiverReach> resolveRiverReaches(const RiverWaterContext& ctx, double seconds, core::Workers* workers);
double riverDepthScale(std::span<const RiverReach> reaches, double inventory);

} // namespace derivean::channels::detail
