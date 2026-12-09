#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"

namespace derivean::simulation::coolingChannel {

[[nodiscard]] constexpr double columnMassPerMeter(const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry) noexcept {
    return geometry.densityKilogramsPerCubicMeter * geometry.cellLengthMeters * geometry.widthMeters;
}

} // namespace derivean::simulation::coolingChannel
