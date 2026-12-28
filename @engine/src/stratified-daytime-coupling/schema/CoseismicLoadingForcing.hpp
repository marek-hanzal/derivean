#pragma once

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Transient coseismic ground-motion forcing applied to StratifiedMatterVolume spans to evaluate
// overhang/arch collapse, slope destabilization, and fracture-damage permeability surges.
struct CoseismicLoadingForcing {
    bool enableCoseismicLoading = false;
    double peakGroundAccelerationHorizontalMetersPerSecondSquared = 0.0;
    double peakGroundAccelerationVerticalMetersPerSecondSquared = 0.0;
    // Signed local (east, north, up) ground acceleration components preserving true directional azimuth.
    double groundAccelerationEastMetersPerSecondSquared = 0.0;
    double groundAccelerationNorthMetersPerSecondSquared = 0.0;
    double groundAccelerationUpMetersPerSecondSquared = 0.0;
    double dynamicShearStressPascals = 0.0;
    double coseismicShearStrain = 0.0;
    double epicenterEastMeters = 0.0;
    double epicenterNorthMeters = 0.0;
    // <= 0 applies uniform forcing across the tile; > 0 applies smooth radial 1 / (1 + (r / R)^2) decay.
    double attenuationRadiusMeters = 0.0;
    double damageInitiationAccelerationMetersPerSecondSquared =
        defaultCoseismicDamageInitiationAccelerationMetersPerSecondSquared;
    double damageAccumulationScale = defaultCoseismicDamageAccumulationScale;
    bool emitCollapsedDebrisRecords = true;
    // False deposits collapsed arches locally onto underlying floor talus inside StratifiedMatterVolume;
    // true exports collapsed mass into the ballistic export ledger for external ballistic flight.
    bool exportCollapsedMassToBallisticQueue = false;
    bool synchronizeCoupledSurfaceFlowBeds = true;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
