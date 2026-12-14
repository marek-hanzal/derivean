#pragma once
#include <cstdint>

namespace derivean::world {
struct ExposedMatterContribution {
    std::uint32_t point;
    double areaSquareMeters;
};
} // namespace derivean::world
