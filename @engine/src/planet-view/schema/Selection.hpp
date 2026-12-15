#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::planetView {

struct Selection {
    world::Vector3Double positionMeters{};
    world::Vector3Double surfaceDirectionUnit{1.0, 0.0, 0.0};
    std::uint32_t columnIndex = 0U;
    double depthMeters = 0.0;

    bool operator==(const Selection&) const = default;
};

} // namespace derivean::engine::planetView
