#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Radial cuts above the reference sphere, on the marker's current ray.
// Width and lengths use the indexed equal-area profile on that sphere.
struct MagmaContact {
    std::uint32_t markerIndex{};
    std::uint32_t cellIndex{};
    world::Vector3Double direction{};
    double sourceHeightMeters{};
    double outletHeightMeters{};
    double mouthWidthMeters{};
    double halfLengthMeters{};
    double tipLengthMeters{};
    double hostThicknessMeters{}; // Volume per unit reference area before the transfer.
};

} // namespace derivean::simulation::planet
