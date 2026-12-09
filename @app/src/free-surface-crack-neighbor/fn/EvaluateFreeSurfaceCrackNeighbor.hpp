#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRuptureEvent.hpp"
#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackNeighbor {

[[nodiscard]] std::optional<simulation::crackNeighborOpening::CrackNeighborOpening> evaluateFreeSurfaceCrackNeighbor(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint,
    const simulation::crackBridgeRupture::CrackBridgeRuptureEvent& rupture) noexcept;

} // namespace derivean::application::freeSurfaceCrackNeighbor
