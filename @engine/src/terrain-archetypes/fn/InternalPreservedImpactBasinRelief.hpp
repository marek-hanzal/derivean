#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

// Smooth complex-crater bowl, raised rim, and central uplift profile (Pike 1977; Melosh 1989; docs/credits.md) driven
// by #687 preservedImpactBasinWeight / Radius / RadialNormalized. Smoothly reaches 0.0 at radialNormalized == 1.0.
// Shared uniformly across EvaluateArchetypeLandCornerElevation, ContinuousSurfaceElevation, SampleSurfaceCollisionTile,
// SampleColumnContextClipmapCell, SampleFarFieldAimSupportElevation, and SamplePlanetaryMesoSeedGrid.
[[nodiscard]] inline double evaluatePreservedImpactBasinElevationDeltaMeters(double weight, double radiusMeters,
                                                                             double radialNormalized) noexcept {
    if (weight <= 1.0e-4 || radiusMeters < 500.0 || radialNormalized >= 1.0) {
        return 0.0;
    }
    const auto smoothstep = [](double edgeLow, double edgeHigh, double value) noexcept {
        return branchlessMath::evaluateHermiteSmoothStepBranchless(edgeLow, edgeHigh, value);
    };
    const double clampedRadius = std::clamp(radiusMeters, 1'500.0, 20'000.0);
    const double bowlDepthMeters = std::min(190.0, 0.036 * clampedRadius);
    constexpr double rimCrestFraction = 0.62;
    const double bowlShape = 1.0 - smoothstep(0.0, rimCrestFraction, radialNormalized) *
                                       smoothstep(0.18, rimCrestFraction, radialNormalized);
    const double rimInnerRise = smoothstep(0.42, rimCrestFraction, radialNormalized);
    const double rimOuterDecay = 1.0 - smoothstep(rimCrestFraction, 0.98, radialNormalized);
    const double rimLiftMeters = bowlDepthMeters * 0.28 * rimInnerRise * rimOuterDecay;
    const double centralPeakGate = smoothstep(6'500.0, 14'000.0, clampedRadius);
    const double centralPeakMeters =
        bowlDepthMeters * 0.24 * centralPeakGate * (1.0 - smoothstep(0.0, 0.22, radialNormalized));
    return weight * (-bowlDepthMeters * bowlShape + rimLiftMeters + centralPeakMeters);
}

} // namespace derivean::engine::terrainArchetypes::detail
