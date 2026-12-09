#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRuptureEvent.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "free-surface-crack-neighbor/schema/FreeSurfaceCrackNeighbor.hpp"
#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

namespace derivean::application::freeSurfaceCrackNeighbor {

[[nodiscard]] FreeSurfaceCrackNeighbor evaluateFreeSurfaceCrackNeighbor(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint,
    const simulation::crackBridgeRupture::CrackBridgeRuptureEvent& rupture) noexcept;

} // namespace derivean::application::freeSurfaceCrackNeighbor
