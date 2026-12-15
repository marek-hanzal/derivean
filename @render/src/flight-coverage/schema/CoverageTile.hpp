#pragma once
#include "camera/schema/FlightViewport.hpp"
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include <array>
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
    // One bit per drawable pixel inside the tile. The common path keeps its single crop.
    std::array<std::uint16_t, FlightCoverageBudget::tileEdgePixels> support{};
    bool split = false;
    bool nativeOverlap = false;
};
} // namespace derivean::render::flightCoverage
