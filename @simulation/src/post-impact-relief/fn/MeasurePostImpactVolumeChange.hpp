#pragma once

#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

[[nodiscard]] constexpr double volumeChangeFromSolidificationCubicMeters(double massKilograms, double solidMassFraction,
                                                                         double liquidDensity,
                                                                         double solidDensity) noexcept {
    return massKilograms * solidMassFraction * (1.0 / solidDensity - 1.0 / liquidDensity);
}

[[nodiscard]] constexpr double measurePostImpactVolumeChangeCubicMetersPerSquareMeter(
    double solidDepthMeters) noexcept {
    const double depth = std::clamp(solidDepthMeters, 0.0, surfaceRadiusMeters - coreRadiusMeters);
    const double depthRatio = depth / surfaceRadiusMeters;
    const double originalVolumePerSquareMeter = depth * (1.0 - depthRatio + depthRatio * depthRatio / 3.0);
    const double massPerSquareMeter = mantleDensityKilogramsPerCubicMeter * originalVolumePerSquareMeter;
    return volumeChangeFromSolidificationCubicMeters(massPerSquareMeter, 1.0, mantleDensityKilogramsPerCubicMeter,
                                                     mantleSolidDensityKilogramsPerCubicMeter);
}

} // namespace derivean::simulation::postImpact
