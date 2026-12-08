#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnGeometry.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"

#include <optional>

namespace derivean::simulation::connectedLiquidColumns {

// An incompressible pair with equal columns. Viscous passage losses accumulate as heat in the pair.
[[nodiscard]] std::optional<ConnectedLiquidColumnState> advanceConnectedLiquidColumns(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state, double stepSeconds) noexcept;

} // namespace derivean::simulation::connectedLiquidColumns
