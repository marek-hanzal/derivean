#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelWorkspace.hpp"

namespace derivean::simulation::layeredCoolingChannel {

// The caller can reuse trial and scratch across steps. A failed trial leaves the accepted state intact.
[[nodiscard]] bool advanceLayeredChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    const LayeredCoolingChannelState& state, double stepSeconds,
    LayeredCoolingChannelState& trial, LayeredCoolingChannelWorkspace& workspace);

} // namespace derivean::simulation::layeredCoolingChannel
