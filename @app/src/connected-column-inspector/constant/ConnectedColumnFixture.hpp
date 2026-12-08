#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnGeometry.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"

namespace derivean::application::ui {

// Use the existing square section for both columns and the same narrow gap as the connecting passage.
[[nodiscard]] constexpr simulation::connectedLiquidColumns::ConnectedLiquidColumnGeometry connectedColumnGeometry(
    double gravityMetersPerSecondSquared) noexcept {
    return {
        elasticSampleCrossSectionSquareMeters,
        elasticSampleSideMeters * elasticSampleFluidGapMeters,
        elasticSampleSideMeters,
        elasticSampleFluidGapMeters,
        elasticSampleLiquid.carrierDensityKilogramsPerCubicMeter,
        gravityMetersPerSecondSquared,
        elasticSampleFluidViscosityPascalSeconds,
    };
}

// A fully submerged pair is easiest to compare when the imbalance is half the mean height.
inline constexpr double connectedColumnMeanHeightMeters = elasticSampleSideMeters;
inline constexpr double connectedColumnHeightDisplacementMeters = connectedColumnMeanHeightMeters / 2.0;
inline constexpr double connectedColumnDrawingHeightMeters = 2.0 * connectedColumnMeanHeightMeters;

[[nodiscard]] constexpr simulation::connectedLiquidColumns::ConnectedLiquidColumnState initialConnectedColumnState(
    bool equalLevels) noexcept {
    const double displacementMeters = equalLevels ? 0.0 : connectedColumnHeightDisplacementMeters;
    return {
        (connectedColumnMeanHeightMeters + displacementMeters) * elasticSampleCrossSectionSquareMeters,
        (connectedColumnMeanHeightMeters - displacementMeters) * elasticSampleCrossSectionSquareMeters,
        0.0,
    };
}

static_assert(connectedColumnMeanHeightMeters - connectedColumnHeightDisplacementMeters > elasticSampleFluidGapMeters);

} // namespace derivean::application::ui
