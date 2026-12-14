#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>

namespace derivean::engine::terrainDetail {
struct SourceFace {
    std::array<world::Vector3Double, 3> corners;
    std::uint32_t point;
    unsigned opposite;
};
} // namespace derivean::engine::terrainDetail
