#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

namespace derivean::simulation::layeredCoolingChannel {

// Refine each geometric layer by the same number of subdivisions for comparison at fixed depth.
[[nodiscard]] LayeredCoolingChannelState initializeLayeredChannel(
    const freeSurfaceChannel::FreeSurfaceChannelState& channel, double referenceDepthMeters,
    const conductiveLayerColumn::ConductiveColumnProperties& properties, unsigned int subdivisions = 1U);

} // namespace derivean::simulation::layeredCoolingChannel
