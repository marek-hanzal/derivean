#pragma once

#include "channels/type/ChannelsContext.hpp"
#include "geometry/type/Vec3.hpp"
#include "hydrology/fn/RiverSection.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::landform {
struct LandformColumn;
struct LandformDrainage;
} // namespace derivean::landform

namespace derivean::channels {

struct RoutedChannel {
    uint32_t channel{};
    int32_t fineOutlet{-1};
    hydrology::RiverSection section;
    hydrology::RiverSectionFlow water;
    geometry::Vec3 axis;
    double lengthM{}, quadraticM{}, cubic{};
    std::array<double, 2> uncutRiseM{};
};

std::vector<RoutedChannel> routeChannelWater(const ChannelFlowContext& ctx,
                                             std::span<const landform::LandformColumn> columns,
                                             const landform::LandformDrainage& drainage);

} // namespace derivean::channels
