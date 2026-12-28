#pragma once

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Physical specification of one transient paraboloidal impactor cavity excavating arbitrary
// Multi-Span RLE stacks with conserved Melosh (1989) ejecta rim deposition and shock fracturing.
struct ImpactorExcavationSpecification {
    double impactCenterEastMeters = 0.0;
    double impactCenterNorthMeters = 0.0;
    double transientCavityRadiusMeters = 0.0;
    double transientCavityDepthMeters = 0.0;
    double ejectaRimOuterRadiusMultiplier = defaultImpactorEjectaRimOuterRadiusMultiplier;
    double escapedEjectaFraction = 0.0;
    double subCraterFractureRadiusMultiplier = defaultImpactorSubCraterFractureRadiusMultiplier;
    double peakShockDamageFraction = defaultImpactorPeakShockDamageFraction;
    double impactThermalHeatingKelvin = 0.0;
    bool useExplicitReferenceElevation = false;
    double explicitReferenceElevationMeters = 0.0;
    bool synchronizeCoupledSurfaceFlowBeds = true;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
