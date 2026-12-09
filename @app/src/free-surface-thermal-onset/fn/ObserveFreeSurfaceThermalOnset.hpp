#pragma once

#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

namespace derivean::application::freeSurfaceThermalOnset {

// Observe each accepted cooling step until both independent strength cases have reached onset.
void observeFreeSurfaceThermalOnset(FreeSurfaceThermalOnsetHistory& history,
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, double elapsedSeconds);

} // namespace derivean::application::freeSurfaceThermalOnset
