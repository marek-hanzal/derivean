#pragma once

#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "free-surface-neighbor-edge-crack/constant/FreeSurfaceNeighborEdgeCrackFixture.hpp"
#include "free-surface-neighbor-edge-crack/schema/FreeSurfaceNeighborEdgeCrack.hpp"
#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

#include <array>
#include <optional>

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

[[nodiscard]] std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()>
evaluateFreeSurfaceNeighborEdgeCracks(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint) noexcept;

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
