#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>

namespace derivean::engine::terrainDetail {
struct Triangle {
    // Planet XYZ, outward winding and unit normal. Index the matching Coverage::source material column.
    std::array<world::Vector3Double, 3> cornersMeters;
    world::Vector3Double outward;
    std::uint32_t point;

    bool operator==(const Triangle&) const = default;
};
} // namespace derivean::engine::terrainDetail
