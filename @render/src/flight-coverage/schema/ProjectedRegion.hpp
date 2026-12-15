#pragma once
#include "camera/schema/FlightViewport.hpp"
#include <cstddef>

namespace derivean::render::flightCoverage {
struct ProjectedRegion {
    std::size_t index;
    engine::camera::FlightViewport bounds;
    std::size_t first = 0;
    std::size_t count = 0;
};
} // namespace derivean::render::flightCoverage
