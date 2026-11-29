#pragma once

#include "granular/type/Sand.hpp"

namespace derivean {

void releaseSandNear(SandState& sand, VoxelWorld& world, std::vector<Cell>& changed, size_t first);

} // namespace derivean
