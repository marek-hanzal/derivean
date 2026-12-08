#pragma once

#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"

namespace derivean::application::ui {

// One tenth of the face width gives the fixture a narrow gap.
inline constexpr double flowShearGapMeters = elasticSampleSideMeters / 10.0;
inline constexpr auto flowShearLiquid = simulation::settlingInterface::referenceInterfaceMixture.sphere.material;
inline constexpr double flowShearViscosityPascalSeconds = flowShearLiquid.carrierDynamicViscosityPascalSeconds;
// Low-Reynolds-number drive preset. The controls compare half, full and reversed speed.
inline constexpr double flowShearMaximumSpeedMetersPerSecond = 0.1;
inline constexpr double flowShearReferenceSpeedMetersPerSecond = flowShearMaximumSpeedMetersPerSecond / 2.0;
static_assert(flowShearLiquid.carrierDensityKilogramsPerCubicMeter * flowShearMaximumSpeedMetersPerSecond *
    flowShearGapMeters / flowShearViscosityPascalSeconds < 0.1);

} // namespace derivean::application::ui
