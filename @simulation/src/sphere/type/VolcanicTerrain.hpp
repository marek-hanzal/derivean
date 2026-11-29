#pragma once

#include "sphere/type/GeoEvents.hpp"

namespace derivean::sim {

struct VolcanicVent {
    GeoSite site;
    double baseRadiusM{};
    double heightM{};
    double craterRadiusM{};
    double craterDepthM{};
};

struct VolcanicRelief {
    double riseM{};
    double slope{};
    bool silicic{};
};

} // namespace derivean::sim
