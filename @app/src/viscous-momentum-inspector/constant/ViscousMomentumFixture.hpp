#pragma once

#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"
#include "flow-driven-shear-inspector/constant/FlowDrivenShearFixture.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

namespace derivean::application::ui {

// Bisect the existing fluid gap into two equal slabs and release the upper slab at the earlier drive speed.
inline constexpr double momentumSlabThicknessMeters = elasticSampleFluidGapMeters / 2.0;
inline constexpr double momentumSlabMassKilograms = elasticSampleLiquid.carrierDensityKilogramsPerCubicMeter *
    elasticSampleCrossSectionSquareMeters * momentumSlabThicknessMeters;
inline constexpr simulation::viscousMomentumExchange::ViscousMomentumFace momentumFixtureFace{
    momentumSlabMassKilograms, momentumSlabMassKilograms, elasticSampleCrossSectionSquareMeters,
    momentumSlabThicknessMeters, elasticSampleFluidViscosityPascalSeconds,
};
inline constexpr simulation::viscousMomentumExchange::ViscousMomentumState momentumFixtureInitialState{
    momentumSlabMassKilograms * flowShearMaximumSpeedMetersPerSecond, 0.0, 0.0,
};

} // namespace derivean::application::ui
