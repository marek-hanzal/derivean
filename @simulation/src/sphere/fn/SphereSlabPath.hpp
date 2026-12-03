#pragma once

#include "petrology/constant/Crust.hpp"
#include "tectonics/type/SlabPath.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::sim {

// Conrad & Lithgow-Bertelloni (2004) §3–4; Schellart et al. (2007), credits/planet.md:
// maximum overriding-margin trench-suction share of net horizontal slab pull.
inline constexpr double MaxTrenchSuctionShare = 0.50;

struct SlabDynamicsInput {
    double donorLidM{};
    double donorIntactTeM{};
    double donorExcessKgM2{};            // pre-eclogite column buoyancy anomaly (kg/m², >0 dense)
    double overridingTrenchwardMPerYr{}; // overriding-plate velocity toward trench in mantle frame (m/yr)
    double convergenceMPerYr{};          // trench-normal convergence rate (m/yr)
    double mantleViscRatio{1.0};         // mantleSolidViscosityRatio(ambientK)
};

struct SlabDynamics {
    double dipRad{petrology::SlabDefaultDipRad};  // dynamic upper-mantle slab dip (rad)
    double rollbackSpeedMPerYr{};      // seaward trench-retreat velocity (m/yr, >= 0)
    double rollbackPropensity{};       // 0..1 dimensionless rollback drive
    double arcOffsetM{petrology::SlabArcOffsetM}; // horizontal trench-to-arc offset H_arc / tan(dip) (m)
    double arcPathM{petrology::SlabArcPathM};     // down-dip trench-to-arc path length H_arc / sin(dip) (m)
};

struct SlabPathAdvance {
    tectonics::SlabPathMaterial delivered;
    double deliveredExcessKg{};
    double dissolvedCarbonateMol{}; // carbonate dissolved by slab pore fluid at arc depth (Lan et al. 2023)
    double arcTopPressurePa{};      // felsic-sediment-weighted slab top pressure at arc exit
    double arcTopKelvin{};          // felsic-sediment-weighted slab top temperature at arc exit
    double deliveredThermalDeficitJ{}; // J thermal enthalpy deficit carried into deep slab stock
};

struct SlabPathReturn {
    tectonics::SlabPathMaterial material;
    double areaM2{};
    double lidVolumeM3{};
    double remainingWaterM3{};
};

// Net horizontal slab-pull transmission efficiency (~14% of negative buoyancy weight;
// Schellart 2004; Conrad & Lithgow-Bertelloni 2002; Forsyth & Uyeda 1975; Turcotte & Schubert
// 2014, credits/planet.md), horizontal slab-pull ceiling (5.3 TN/m), and upper-mantle deep-slab
// residence time (24 Myr; Syracuse et al. 2010; Stein & Stein 1996).
inline constexpr double SlabStressGuideEfficiency = 0.14;
inline constexpr double MaxNetSlabPullNPerM = 5.3e12;
inline constexpr double DeepSlabResidenceYears = 24.0e6;
// Li & Gurnis (2024), credits/planet.md: characteristic shear-zone weakening slip (~6 km).
inline constexpr double SlabFaultWeakeningSlipM = 6'000.0;

inline constexpr double inheritedFaultStrengthShare(double slipM) {
    return 1.0 - (1.0 - petrology::MinFaultFriction) * std::clamp(slipM / SlabFaultWeakeningSlipM, 0.0, 1.0);
}

inline constexpr double slabBendRadiusM() {
    return (petrology::SlabArcOffsetM * petrology::SlabArcOffsetM + petrology::SlabArcDepthM * petrology::SlabArcDepthM) / (2.0 * petrology::SlabArcDepthM);
}
// Dip-dependent slab geometry (Syracuse & Abers 2006; Lallemand et al. 2005; Buffett & Rowley 2006):
// descent sin(dip), trench-to-arc offset H_arc / tan(dip), down-dip path H_arc / sin(dip),
// and circular hinge bend radius H_arc / (1 - cos(dip)).
double slabDescent(double dipRad);
double slabArcOffsetM(double dipRad);
double slabArcPathM(double dipRad);
double slabBendRadiusM(double dipRad);
// Dynamic slab dip, trench-retreat velocity, and dip-dependent arc geometry from slab
// negative buoyancy, flexural bending resistance, upper-plate motion in the mantle reference
// frame, and Stokes mantle return-flow drag (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008; Syracuse & Abers 2006).
SlabDynamics computeSlabDynamics(const SlabDynamicsInput& input);
// Seaward trench-suction traction per trench metre (N/m) exerted on the overriding margin
// during slab rollback (Conrad & Lithgow-Bertelloni 2004; Schellart et al. 2007; Lallemand et al. 2005).
double slabTrenchSuctionNPerM(double netSlabPullNPerM, double dipRad, double rollbackPropensity);
// Lallemand et al. (2008) Eqs. 3–5; Buffett & Rowley (2006); Turcotte & Schubert (2014):
// elastic-plastic slab bending force per trench metre D(T_e,bend) / (2 R_bend^2) with plastic
// bending yield bound derived from Byerlee/Anderson yield moment equivalence.
double slabBendingForceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Physical trench-hinge resistance (N/m) combining elastic-plastic bending (Lallemand et al. 2008;
// Buffett & Rowley 2006) and megathrust contact shear resistance across Wada & Wang (2009)
// decoupling depth (min(donorLidM, ArcDecouplingDepthM) / sin(dip); Gao & Wang 2014).
double slabHingeResistanceNPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Attached slab mass per trench metre (kg/m) whose down-dip gravitational pull (g * sin(dip))
// overcomes the weakened megathrust hinge resistance (MinFaultFriction * hinge; Gao & Wang 2014).
double activeSlabPullThresholdKgPerM(double intactElasticThicknessM, double donorLidM, double dipRad = -1.0);
// Watts (2001) Eq. 3.16; Turcotte & Schubert (2014) Eq. 3.128: flexural outer-rise half-wavelength
// pi * alpha = pi * (4 D(T_e) / ((rho_m - rho_w) g))^(1/4), evaluated with IEEE-754 exact sqrt.
double outerRiseFlexuralHalfWaveM(double intactElasticThicknessM);
inline constexpr double slabPathBurialM(double acceptedDistanceM) { return acceptedDistanceM * petrology::SlabDescent; }
inline constexpr double slabPathDistanceM(double burialM) { return burialM / petrology::SlabDescent; }
double slabPathBurialM(double acceptedDistanceM, double dipRad);
double slabPathDistanceM(double burialM, double dipRad);
tectonics::SlabPathMaterial slabPathInventory(const tectonics::SlabPath& path);

// Material enters at the trench and travels only with accepted underthrusting.
// Only the portion that passes the represented arc depth enters deep transit.
SlabPathAdvance advanceSlabPath(tectonics::SlabPath& path, double acceptedDistanceM, tectonics::SlabPathIntake intake,
                                double dtYears, double ambientKelvin);

// Fast-path for stalled shallow slabs (zero accepted distance, zero incoming material):
// conducts heat, updates signedAttachedKg, and returns remaining path water in a single pass.
double advanceSlabPathStalled(tectonics::SlabPath& path, double dtYears, double ambientKelvin);

// Buoyant exhumation back up the dipping interface when net buoyancy exceeds
// trench compression plus attached deep pull, conserving rock, water, carbon, and lid.
SlabPathReturn retreatSlabPath(tectonics::SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin);

} // namespace derivean::sim
