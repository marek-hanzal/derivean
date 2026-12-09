#pragma once

#include "crack-neighbor-opening/schema/PrestressedCrackNeighborOpening.hpp"
#include "free-surface-neighbor-edge-crack/constant/FreeSurfaceNeighborEdgeCrackFixture.hpp"
#include "free-surface-neighbor-edge-crack/schema/FreeSurfaceNeighborEdgeCrack.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

[[nodiscard]] std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()>
evaluateFreeSurfaceNeighborEdgeCracks(
    double grossAreaSquareMeters, const simulation::crackNeighborOpening::PrestressedCrackNeighborOpening& loading) noexcept;

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
