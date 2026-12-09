#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"

#include <optional>

namespace derivean::simulation::freeSurfaceChannel {

[[nodiscard]] std::optional<FreeSurfaceChannelState> advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds);

} // namespace derivean::simulation::freeSurfaceChannel
