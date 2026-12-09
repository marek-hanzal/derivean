#pragma once

#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"

namespace derivean::application::ui {

// One tenth of the face width gives the fixture a narrow gap.
inline constexpr double elasticSampleFluidGapMeters = elasticSampleSideMeters / 10.0;
inline constexpr auto elasticSampleLiquid = simulation::settlingInterface::referenceInterfaceMixture.sphere.material;
inline constexpr double elasticSampleFluidViscosityPascalSeconds = elasticSampleLiquid.carrierDynamicViscosityPascalSeconds;

} // namespace derivean::application::ui
