#pragma once

#include "geometry/type/Vec3.hpp"
#include "hydrology/fn/RiverSection.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::planet { struct Planet; }
namespace derivean::geomorphology {
struct LandformColumn;
struct LandformDrainage;
} // namespace derivean::geomorphology

namespace derivean::hydrology {

struct RoutedChannel {
    uint32_t channel{};
    int32_t fineOutlet{-1};
    RiverSection section;
    RiverSectionFlow water;
    geometry::Vec3 axis;
    double lengthM{}, quadraticM{}, cubic{};
    std::array<double, 2> uncutRiseM{};
};

std::vector<RoutedChannel> routeChannelWater(const planet::Planet& planet,
                                             std::span<const geomorphology::LandformColumn> columns,
                                             const geomorphology::LandformDrainage& drainage);

} // namespace derivean::hydrology
