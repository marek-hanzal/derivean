#pragma once
#include <cstddef>

namespace derivean::engine::execution::detail {
struct WorkIndex {
    std::size_t group;
    std::size_t node;
};
} // namespace derivean::engine::execution::detail
