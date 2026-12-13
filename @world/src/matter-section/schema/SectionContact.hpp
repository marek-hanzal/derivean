#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include "matter-section/schema/SectionCoordinate.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::world {
struct SectionContact {
    std::uint32_t point;
    std::array<Vector3Double, 3> cornersMeters;
    bool requestedSide;
    bool coincident;
    std::array<SectionInequality, 3> edges;
    SectionCoordinate lower{1, 1};
    SectionCoordinate upper{0, 0};
    std::size_t group = 0;
    bool eligible = false;
};
} // namespace derivean::world
