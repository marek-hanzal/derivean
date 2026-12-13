#pragma once

#include <cmath>

namespace derivean::world {

// Signed volume between concentric spherical faces per unit area at
// the reference radius. Keep the small difference outside the cubes.
[[nodiscard]] constexpr double equivalentHeightMeters(double radiusMeters, double heightMeters) noexcept {
    const double ratio = heightMeters / radiusMeters;
    return heightMeters * (1. + ratio * (1. + ratio / 3.));
}

[[nodiscard]] inline double radialHeightMeters(double radiusMeters, double equivalentMeters) noexcept {
    // Solve the factored cubic by Newton iteration near the surface.
    // Avoid subtracting two planetary radii when reading sub-voxel changes.
    double height = equivalentMeters;
    if (std::abs(equivalentMeters) > radiusMeters / 64.) {
        const double ratio = std::cbrt(1. + 3. * equivalentMeters / radiusMeters);
        return 3. * equivalentMeters / (1. + ratio * (1. + ratio));
    }
    for (unsigned iteration = 0; iteration < 3; ++iteration) {
        const double ratio = 1. + height / radiusMeters;
        height += (equivalentMeters - equivalentHeightMeters(radiusMeters, height)) / (ratio * ratio);
    }
    return height;
}

} // namespace derivean::world
