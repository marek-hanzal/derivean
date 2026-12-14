#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
struct SpatialChange {
    // An absent field indicates a change to the shared representation.
    std::optional<std::string> field;
    world::SpaceBox region;
};
} // namespace derivean::simulation::refinement
