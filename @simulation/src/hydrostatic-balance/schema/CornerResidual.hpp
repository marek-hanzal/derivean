#pragma once
#include <cstddef>

namespace derivean::simulation::hydrostatic {
struct CornerResidual {
    // Relative and absolute maxima can occur at different nodes. The indices locate the relative maximum.
    std::size_t worstPoint{};
    std::size_t worstCorner{};
    double maximumRelativeResidual{};
    double maximumAccelerationMetersPerSecondSquared{};
};
} // namespace derivean::simulation::hydrostatic
