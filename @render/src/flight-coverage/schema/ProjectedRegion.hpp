#pragma once
#include "camera/schema/FlightViewport.hpp"
#include <cstddef>

namespace derivean::render::flightCoverage {
struct ProjectedRegion {
    std::size_t index;
    engine::camera::FlightViewport bounds;
    // Zero blocks only the overlapping crops when source inspection runs out.
    std::size_t count = 0;
};
} // namespace derivean::render::flightCoverage
