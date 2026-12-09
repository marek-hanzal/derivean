#pragma once

#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"
#include "crack-neighbor-opening/schema/PrestressedCrackNeighborOpening.hpp"

#include "free-surface-neighbor-edge-crack/constant/FreeSurfaceNeighborEdgeCrackFixture.hpp"
#include "free-surface-neighbor-edge-crack/schema/FreeSurfaceNeighborEdgeCrack.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackNeighbor {

struct FreeSurfaceCrackNeighbor {
    std::optional<simulation::crackNeighborOpening::CrackNeighborOpening> control;
    std::optional<simulation::crackNeighborOpening::PrestressedCrackNeighborOpening> prestressed;
    std::array<std::optional<freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack>,
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.size()> edgeCracks;
};

} // namespace derivean::application::freeSurfaceCrackNeighbor
