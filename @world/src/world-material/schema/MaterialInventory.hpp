#pragma once

#include "world-balance/schema/TransferRoute.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-magma/schema/MagmaInventory.hpp"
#include "world-material/schema/MaterialBlock.hpp"
#include "world-material/schema/MaterialComposition.hpp"
#include "world-material/schema/MaterialDefinition.hpp"

#include "world-layout/schema/MaterialLayout.hpp"

#include "world-body/schema/MovingPart.hpp"
#include "world-body/schema/PartPatchAddress.hpp"
#include "world-flux/schema/FaceContinuation.hpp"
#include "world-transfer/schema/MaterialTransferEvent.hpp"
#include "world-underthrust/schema/Underthrust.hpp"
#include "world-volume/schema/VolumePartition.hpp"
#include <map>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::world {

class BlockStore;
struct Terrain;

struct MaterialInventory {
    std::shared_ptr<const WorldGrid> grid;
    std::vector<MaterialDefinition> definitions;
    std::vector<MaterialComposition> compositions;
    std::vector<std::string> events;
    std::array<std::vector<std::shared_ptr<const MaterialBlock>>, centerBlock + 1> blocks;
    std::map<TransferRoute, MaterialBalance> remainders{};
    std::map<VolumeAddress, MaterialLayout> layouts{};
    std::map<PartIdentity, MovingPart> movingParts{};
    std::map<VolumeAddress, std::vector<PartPatchAddress>> partIndex{};
    std::uint64_t nextIdentifier{1};
    VolumePartition partition{};
    FaceContinuation faceContinuation{};
    std::vector<MaterialTransferEvent> history{};
    // Even an interval releasing only fractional tails advances the continuation.
    std::optional<std::pair<double, double>> lastTransferInstant{};
    // Modified planes override the immutable backing generation.
    std::shared_ptr<BlockStore> backing{};
    // Empty means the material boundary coincides with the reference sphere.
    std::vector<double> surfaceDisplacementsMeters{};
    // When present, move the next spherical face inward of the reference surface
    // independently. Positive displacements on either face point outward.
    std::vector<double> basalDisplacementsMeters{};
    // Strictly ordered by host cell and side, at most one incoming body per side.
    std::vector<Underthrust> underthrusts{};
    MagmaInventory magma{};
    // Reconstructed from this revision's upper stocks and contact displacements.
    std::shared_ptr<const Terrain> terrain{};
    // Signed sub-quantum mass residual per directed overlap, in kilograms.
    std::map<std::pair<VolumeAddress, VolumeAddress>, double> massResiduals{};
};

} // namespace derivean::world
