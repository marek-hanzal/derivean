#pragma once
#include "world-cut/schema/CarriedCut.hpp"
#include "world-layout/schema/FacePulse.hpp"
#include "world-layout/schema/MaterialFill.hpp"
#include "world-voxel/schema/MetricCube.hpp"

namespace derivean::world {
// A replacement in a fixed root. The root clips its extent, not its internal interface.
// An empty fill represents an extracted volume that is available for placement.
struct MaterialInsert {
    MetricCube cube;
    MaterialFill fill{};
    std::optional<CarriedCut> cut{};
    MaterialFill other{};
    std::vector<FacePulse> outgoing{};
};
} // namespace derivean::world
