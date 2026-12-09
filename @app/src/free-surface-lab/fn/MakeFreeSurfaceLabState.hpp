#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] simulation::freeSurfaceChannel::FreeSurfaceChannelState makeFreeSurfaceLabState(bool flatStart);

} // namespace derivean::application::freeSurfaceLab
