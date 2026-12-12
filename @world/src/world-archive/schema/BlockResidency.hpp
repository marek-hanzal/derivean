#pragma once
#include <cstddef>

namespace derivean::world {
struct BlockResidency {
    std::size_t capacity{};
    std::size_t stored{};
    std::size_t cached{};
    std::size_t modified{};
    std::size_t reads{};
    std::size_t evictions{};
};
} // namespace derivean::world
