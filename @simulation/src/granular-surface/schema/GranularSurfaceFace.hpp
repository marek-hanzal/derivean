#pragma once

#include <cstddef>

namespace derivean::simulation::granularSurface {

struct GranularSurfaceFace {
    std::size_t firstCell;
    std::size_t secondCell;
};

} // namespace derivean::simulation::granularSurface
