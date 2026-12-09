#pragma once

#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelWorkspace.hpp"
#include "live-cooling-lid/schema/LiveCoolingLidState.hpp"

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] bool advanceFreeSurfaceLabStep(
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& trial,
    simulation::layeredCoolingChannel::LayeredCoolingChannelWorkspace& workspace,
    freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    simulation::liveCoolingLid::LiveCoolingLidState& liveLid, double nextTimeSeconds);

} // namespace derivean::application::freeSurfaceLab
