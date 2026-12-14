#pragma once
#include <cstddef>
#include <vector>

namespace derivean::simulation::refinement {
struct FrozenRefinement {
    std::size_t representative;
    std::vector<std::size_t> dependencies;
};
} // namespace derivean::simulation::refinement
