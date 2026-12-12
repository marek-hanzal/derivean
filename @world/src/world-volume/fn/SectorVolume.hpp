#pragma once

namespace derivean::world {

// Factored difference of cubes avoids losing thin radial intervals.
[[nodiscard]] constexpr double integratedVolumeCubicMeters(double solidAngleSteradians, double innerRadiusMeters,
                                                           double outerRadiusMeters, double thicknessMeters) noexcept {
    return solidAngleSteradians * thicknessMeters *
           (outerRadiusMeters * outerRadiusMeters + outerRadiusMeters * innerRadiusMeters +
            innerRadiusMeters * innerRadiusMeters) /
           3.0;
}

[[nodiscard]] constexpr double sectorVolumeCubicMeters(double solidAngleSteradians, double innerRadiusMeters,
                                                       double outerRadiusMeters) noexcept {
    return integratedVolumeCubicMeters(solidAngleSteradians, innerRadiusMeters, outerRadiusMeters,
                                       outerRadiusMeters - innerRadiusMeters);
}

} // namespace derivean::world
