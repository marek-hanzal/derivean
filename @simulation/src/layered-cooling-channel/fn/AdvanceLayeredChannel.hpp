#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

#include <optional>

namespace derivean::simulation::layeredCoolingChannel {

[[nodiscard]] std::optional<LayeredCoolingChannelState> advanceLayeredChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    const LayeredCoolingChannelState& state, double stepSeconds);

} // namespace derivean::simulation::layeredCoolingChannel
