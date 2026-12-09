#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnGeometry.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnReadings.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"

#include <optional>

namespace derivean::simulation::connectedLiquidColumns {

[[nodiscard]] std::optional<ConnectedLiquidColumnReadings> measureConnectedLiquidColumns(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state) noexcept;

} // namespace derivean::simulation::connectedLiquidColumns
