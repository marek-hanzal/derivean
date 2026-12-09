#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelBalance.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"

namespace derivean::simulation::freeSurfaceChannel {

[[nodiscard]] FreeSurfaceChannelBalance measureFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state) noexcept;

} // namespace derivean::simulation::freeSurfaceChannel
