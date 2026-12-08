#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnGeometry.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"

#include <optional>

namespace derivean::simulation::connectedLiquidColumns {

// An incompressible, inviscid pair with equal column sections and a passage submerged for the whole motion.
[[nodiscard]] std::optional<ConnectedLiquidColumnState> advanceConnectedLiquidColumns(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state, double stepSeconds) noexcept;

} // namespace derivean::simulation::connectedLiquidColumns
