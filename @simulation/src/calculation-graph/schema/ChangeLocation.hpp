#pragma once
#include <cstdint>

namespace derivean::simulation::graph {
template <typename Position> struct ChangeLocation {
    std::uint64_t area;
    Position position;
};
} // namespace derivean::simulation::graph
