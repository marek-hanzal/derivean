#pragma once

namespace derivean::simulation::planePoiseuilleFlow {

// Distance is the fraction of the full gap measured from either wall, in [0, 1].
[[nodiscard]] constexpr double samplePlanePoiseuilleVelocityMetersPerSecond(
    double centerlineSpeedMetersPerSecond, double fractionAcrossGap
) noexcept {
    return centerlineSpeedMetersPerSecond * (4.0 * fractionAcrossGap * (1.0 - fractionAcrossGap));
}

} // namespace derivean::simulation::planePoiseuilleFlow
