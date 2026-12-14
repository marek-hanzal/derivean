#pragma once
#include <cstddef>
#include <cstdint>

namespace derivean::world {
struct MaterialFieldGradientRange {
    std::uint32_t point;
    std::size_t offset;
    std::size_t count;
};
} // namespace derivean::world
