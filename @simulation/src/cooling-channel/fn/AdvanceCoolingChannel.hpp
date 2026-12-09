#pragma once

#include "cooling-channel/schema/CoolingChannelMaterial.hpp"
#include "cooling-channel/schema/CoolingChannelState.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"

#include <optional>

namespace derivean::simulation::coolingChannel {

[[nodiscard]] std::optional<CoolingChannelState> advanceCoolingChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, const CoolingChannelMaterial& material,
    const CoolingChannelState& state, double stepSeconds);

} // namespace derivean::simulation::coolingChannel
