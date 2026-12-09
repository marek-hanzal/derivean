#pragma once

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"

namespace derivean::application::freeSurfaceCrackFeed {

// The inlet is one bench cell long. The slot is one half-strip wide.
inline constexpr double inletLengthMeters = freeSurfaceLab::channelGeometry.cellLengthMeters;
inline constexpr double slotLengthMeters = freeSurfaceLab::channelHalfWidthMeters;

} // namespace derivean::application::freeSurfaceCrackFeed
