#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/fn/RiverSection.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::sim {

struct LandformColumn;
struct LandformDrainage;
struct SpherePlanet;

struct RoutedSphereChannel {
    uint32_t channel{};
    int32_t fineOutlet{-1};
    RiverSection section;
    RiverSectionFlow water;
    geometry::Vec3 axis;
    double lengthM{}, quadraticM{}, cubic{};
    std::array<double, 2> uncutRiseM{};
};

std::vector<RoutedSphereChannel> routeSphereChannelWater(const SpherePlanet& planet,
                                                        std::span<const LandformColumn> columns,
                                                        const LandformDrainage& drainage);

} // namespace derivean::sim
