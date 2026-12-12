#pragma once

#include "world-contact/schema/CutPlane.hpp"
#include "world-voxel/schema/RadialCut.hpp"
#include <optional>
#include <vector>

namespace derivean::world {

struct ContactWindow {
    std::vector<CutPlane> planes;
    std::optional<intersection::RadialCut> lower;
    std::optional<intersection::RadialCut> upper;
};

} // namespace derivean::world
