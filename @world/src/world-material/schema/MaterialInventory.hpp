#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-material/schema/MaterialBlock.hpp"
#include "world-material/schema/MaterialComposition.hpp"
#include "world-material/schema/MaterialDefinition.hpp"

#include <memory>

namespace derivean::world {

struct MaterialInventory {
    std::shared_ptr<const WorldGrid> grid;
    std::vector<MaterialDefinition> definitions;
    std::vector<MaterialComposition> compositions;
    std::vector<std::string> events;
    std::array<std::vector<MaterialBlock>, centerBlock + 1> blocks;
};

} // namespace derivean::world
