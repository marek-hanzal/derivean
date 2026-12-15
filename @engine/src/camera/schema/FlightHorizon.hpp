#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::camera {
// A fixed orientation reference from the entry sample. No terrain or collision authority.
struct FlightHorizon {
    world::Vector3Double siteMeters;
    world::Vector3Double normal;
    double rangeMeters;

    bool operator==(const FlightHorizon&) const = default;
};
} // namespace derivean::engine::camera
