#pragma once

#include "free-surface-bending/schema/FreeSurfaceBendingAction.hpp"
#include "free-surface-bending/schema/FreeSurfaceBendingTrial.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

namespace derivean::application {

[[nodiscard]] FreeSurfaceBendingTrial evaluateFreeSurfaceBendingTrial(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceBendingAction action);

[[nodiscard]] std::optional<simulation::localStripPressure::LocalStripPressureReading> sampleFreeSurfaceLocalPressure(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state);

} // namespace derivean::application
