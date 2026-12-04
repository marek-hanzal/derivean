#pragma once

#include "petrology/constant/Crust.hpp"
#include "tectonics/constant/Slab.hpp"

namespace derivean::tectonics {

// Conrad & Lithgow-Bertelloni (2004) §3–4; Schellart et al. (2007), credits/planet.md:
// maximum overriding-margin trench-suction share of net horizontal slab pull.
inline constexpr double MaxTrenchSuctionShare = 0.50;

// Net horizontal slab-pull transmission efficiency (~14% of negative buoyancy weight;
// Schellart 2004; Conrad & Lithgow-Bertelloni 2002; Forsyth & Uyeda 1975; Turcotte & Schubert
// 2014, credits/planet.md) and horizontal slab-pull ceiling (5.3 TN/m).
inline constexpr double SlabStressGuideEfficiency = 0.14;
inline constexpr double MaxNetSlabPullNPerM = 5.3e12;

// Dip-dependent slab geometry (Syracuse & Abers 2006; Lallemand et al. 2005; Buffett & Rowley 2006;
// Wu et al. 2008): descent sin(dip), trench-to-arc offset H_arc / tan(dip), down-dip path
// H_arc / sin(dip), and circular hinge bend radius max(100 km, H_arc / (1 - cos(dip))).
// Omitting dipRad evaluates the exact same geometry at petrology::SlabDefaultDipRad.
double slabDescent(double dipRad);
double slabArcOffsetM(double dipRad);
double slabArcPathM(double dipRad);
double slabBendRadiusM(double dipRad = petrology::SlabDefaultDipRad);

// Lallemand et al. (2008) Eqs. 3–5; Buffett & Rowley (2006) Eq. 2; Brace & Kohlstedt (1980);
// Anderson (1951); Turcotte & Schubert (2014) §3.18: elastic-plastic slab bending force per
// trench metre min(D(h_b) / (2 R_bend^2), M_p(h_b) / R_bend) with hydrostatic Byerlee-Anderson
// plastic hinge moment M_p = 0.06322 * rho_m * g * h_b^3.
double slabBendingForceNPerM(double intactElasticThicknessM, double donorLidM,
                             double dipRad = petrology::SlabDefaultDipRad);

// Physical trench-hinge resistance (N/m) combining elastic-plastic bending (Lallemand et al. 2008;
// Buffett & Rowley 2006) and megathrust contact shear resistance across the brittle seismogenic zone
// (min(0.5 * donorLidM, 0.5 * ArcDecouplingDepthM) / sin(dip); Wada & Wang 2009; Gao & Wang 2014).
double slabHingeResistanceNPerM(double intactElasticThicknessM, double donorLidM,
                                double dipRad = petrology::SlabDefaultDipRad);

// Attached slab mass per trench metre (kg/m) whose down-dip gravitational pull (g * sin(dip))
// overcomes the physical trench-hinge resistance (already using the 15 MPa weakened megathrust;
// Gao & Wang 2014).
double activeSlabPullThresholdKgPerM(double intactElasticThicknessM, double donorLidM,
                                     double dipRad = petrology::SlabDefaultDipRad);

// Watts (2001) Eq. 3.16; Turcotte & Schubert (2014) Eq. 3.128: flexural outer-rise half-wavelength
// pi * alpha = pi * (4 D(T_e) / ((rho_m - rho_w) g))^(1/4), evaluated with IEEE-754 exact sqrt.
double outerRiseFlexuralHalfWaveM(double intactElasticThicknessM);

inline constexpr double slabPathBurialM(double acceptedDistanceM) { return acceptedDistanceM * petrology::SlabDescent; }
inline constexpr double slabPathDistanceM(double burialM) { return burialM / petrology::SlabDescent; }
double slabPathBurialM(double acceptedDistanceM, double dipRad);
double slabPathDistanceM(double burialM, double dipRad);

} // namespace derivean::tectonics
