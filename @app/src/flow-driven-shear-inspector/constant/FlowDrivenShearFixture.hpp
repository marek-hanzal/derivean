#pragma once

#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"

namespace derivean::application::ui {

// Low-Reynolds-number drive preset. The controls compare half, full and reversed speed.
inline constexpr double flowShearMaximumSpeedMetersPerSecond = 0.1;
inline constexpr double flowShearReferenceSpeedMetersPerSecond = flowShearMaximumSpeedMetersPerSecond / 2.0;
static_assert(elasticSampleLiquid.carrierDensityKilogramsPerCubicMeter * flowShearMaximumSpeedMetersPerSecond *
    elasticSampleFluidGapMeters / elasticSampleFluidViscosityPascalSeconds < 0.1);

} // namespace derivean::application::ui
