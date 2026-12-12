#pragma once

#include "world-balance/schema/TransferRoute.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-material/schema/MaterialBlock.hpp"
#include "world-material/schema/MaterialComposition.hpp"
#include "world-material/schema/MaterialDefinition.hpp"

#include "world-layout/schema/MaterialLayout.hpp"

#include "world-body/schema/MovingPart.hpp"
#include "world-body/schema/PartPatchAddress.hpp"
#include <map>
#include <memory>

namespace derivean::world {

struct MaterialInventory {
    std::shared_ptr<const WorldGrid> grid;
    std::vector<MaterialDefinition> definitions;
    std::vector<MaterialComposition> compositions;
    std::vector<std::string> events;
    std::array<std::vector<MaterialBlock>, centerBlock + 1> blocks;
    std::map<TransferRoute, MaterialBalance> remainders{};
    std::map<VolumeAddress, MaterialLayout> layouts{};
    std::map<PartIdentity, MovingPart> movingParts{};
    std::map<VolumeAddress, std::vector<PartPatchAddress>> partIndex{};
};

} // namespace derivean::world
