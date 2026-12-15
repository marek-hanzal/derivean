#pragma once
#include "camera/schema/FlightViewport.hpp"
#include <cstddef>
#include <vector>

namespace derivean::render::flightCoverage {
struct CoverageTile {
    engine::camera::FlightViewport footprint{};
    std::vector<std::size_t> regions;
    std::size_t triangles = 0;
    bool narrow = false;
    bool small = false;
    bool departed = false;
};
} // namespace derivean::render::flightCoverage
