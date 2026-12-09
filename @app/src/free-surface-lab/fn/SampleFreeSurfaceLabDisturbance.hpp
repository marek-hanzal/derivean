#pragma once

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"

#include <algorithm>

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] inline double sampleFreeSurfaceLabDisturbance(double distanceFromCenterMeters) noexcept {
    const double normalizedDistance = distanceFromCenterMeters / crestHalfWidthMeters;
    const double shape = std::max(0.0, 1.0 - normalizedDistance * normalizedDistance);
    return shape * shape;
}

} // namespace derivean::application::freeSurfaceLab
