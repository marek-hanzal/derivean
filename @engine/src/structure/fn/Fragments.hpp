#pragma once

#include "structure/type/Collapse.hpp"

namespace derivean {

void extractFragments(VoxelWorld& world, std::vector<Cell>& changed, std::vector<Cell>& cells, CollapseResult& result);

} // namespace derivean
