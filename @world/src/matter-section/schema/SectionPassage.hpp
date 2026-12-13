#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include <array>
#include <cstdint>

namespace derivean::world {
struct SectionPassage {
    std::uint32_t neighbor;
    std::array<SectionInequality, 7> boundaries;
};
} // namespace derivean::world
