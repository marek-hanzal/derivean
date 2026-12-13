#pragma once
#include "matter-section/schema/SectionCoordinate.hpp"
#include <cstdint>
#include <vector>

namespace derivean::world {
struct SectionPatch {
    std::uint32_t point;
    std::vector<SectionCoordinate> polygon;
    double areaSquareMeters;
    bool operator==(const SectionPatch&) const = default;
};
} // namespace derivean::world
