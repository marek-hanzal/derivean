#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include <array>
#include <cstdint>

namespace derivean::world {
struct SectionContact {
    std::uint32_t point;
    std::array<SectionInequality, 3> edges;
};
} // namespace derivean::world
