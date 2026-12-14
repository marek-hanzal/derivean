#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <cstddef>
#include <string>

namespace derivean::simulation::refinement {
struct SpatialRead {
    std::size_t reader;
    std::string field;
    world::SpaceBox region;
};
} // namespace derivean::simulation::refinement
