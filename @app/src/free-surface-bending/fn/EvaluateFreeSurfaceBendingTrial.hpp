#pragma once

#include "free-surface-bending/schema/FreeSurfaceBendingAction.hpp"
#include "free-surface-bending/schema/FreeSurfaceBendingTrial.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

namespace derivean::application {

[[nodiscard]] FreeSurfaceBendingTrial evaluateFreeSurfaceBendingTrial(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceBendingAction action);

} // namespace derivean::application
