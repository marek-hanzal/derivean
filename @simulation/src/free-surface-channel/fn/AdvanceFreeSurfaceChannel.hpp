#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelWorkspace.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::freeSurfaceChannel {

// A depth weight scales both pressure acceleration and volume transfer to preserve their work balance.
[[nodiscard]] std::optional<FreeSurfaceChannelState> advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds,
    std::span<const double> faceDepthWeights = {});

// Read one accepted state and write a distinct trial. Only a successful trial may be published.
[[nodiscard]] bool advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds,
    std::span<const double> faceDepthWeights, FreeSurfaceChannelState& trial, FreeSurfaceChannelWorkspace& workspace);

} // namespace derivean::simulation::freeSurfaceChannel
