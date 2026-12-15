#pragma once
#include "camera/schema/FlightViewport.hpp"

namespace derivean::render::flightCoverage {
struct CoverageTile {
    engine::camera::FlightViewport current{};
    engine::camera::FlightViewport crop{};
    bool small = false;
};
} // namespace derivean::render::flightCoverage
