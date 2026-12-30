#pragma once

namespace derivean::simulation::columnTectonics {

// Interleaved per-edge static visco-plastic rheology and Kaus (2010) gravitational potential energy stabilization
// properties precomputed once per plate velocity solve to avoid L1 set-associativity conflicts across separate arrays.
struct StaticPlateEdgeRheology {
    double meanSolid = 0.0;
    double twoMeanSolid = 0.0;
    double fourMeanSolidLithosphere = 0.0;
    double solidYieldGate = 0.0;
    double meanBrittleThicknessMeters = 0.0;
    double inverseIntactViscosity = 0.0;
    double inverseDamagedViscosity = 0.0;
    double damagedViscosityPascalSeconds = 0.0;
    double faultFloorViscosityPascalSeconds = 0.0;
    double logDamagedViscosity = 0.0;
    double logFaultFloorViscosity = 0.0;
    double yieldStressPascals = 0.0;
    double seedDamage = 0.0;
    double maximumStabilizationViscosityMeters = 0.0;
    double maximumThickenedCrustWeight = 0.0;
    double deltaThickenedCrustWeight = 0.0;
    double meanGravitationalPotentialEnergyStiffness = 0.0;
    double deltaGravitationalPotentialEnergyStiffness = 0.0;
    double unsupportedGravitationalPotentialEnergyCollapseWeight = 0.0;
    double subductionTrenchContrast = 0.0;
    double geometryFactor = 0.0;
};

} // namespace derivean::simulation::columnTectonics
