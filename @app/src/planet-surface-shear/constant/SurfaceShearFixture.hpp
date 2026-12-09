#pragma once

#include "flow-driven-shear-inspector/constant/FlowDrivenShearFixture.hpp"
#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"
#include "surface-shear-fixture/constant/SurfaceShearFixtureDimensions.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

namespace derivean::application {

inline constexpr double surfaceShearContactAreaSquareMeters =
    engine::surfaceExplorer::shearSpecimenWidthMeters * engine::surfaceExplorer::shearSpecimenWidthMeters;
inline constexpr double surfaceShearVoxelMassKilograms =
    simulation::postImpact::mantleSolidDensityKilogramsPerCubicMeter * surfaceShearContactAreaSquareMeters *
    engine::surfaceExplorer::shearSpecimenHeightMeters;
inline constexpr simulation::viscousMomentumExchange::ViscousMomentumFace surfaceShearFace{
    simulation::postImpact::mantleDensityKilogramsPerCubicMeter * engine::surfaceExplorer::shearCarrierLengthMeters *
        engine::surfaceExplorer::shearSpecimenWidthMeters * engine::surfaceExplorer::shearSpecimenHeightMeters,
    engine::surfaceExplorer::shearSpecimenCellCount * surfaceShearVoxelMassKilograms,
    surfaceShearContactAreaSquareMeters,
    0.5 * engine::surfaceExplorer::shearSpecimenHeightMeters,
    ui::elasticSampleFluidViscosityPascalSeconds,
};
inline constexpr simulation::viscousMomentumExchange::ViscousMomentumState surfaceShearInitialMomentum{
    surfaceShearFace.firstMassKilograms * ui::flowShearMaximumSpeedMetersPerSecond, 0.0, 0.0};

// Observe until the relative speed has decayed to exp(-8) of its initial value.
inline constexpr double surfaceShearObservedRelaxationTimes = 8.0;

} // namespace derivean::application
