#pragma once

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

// Brittle-ductile transition reference depth [m] and effective pore/magmatic pressure reduction factor (1 - lambda_p)
// for depth-averaged Byerlee brittle yield across the seismogenic layer [0, z_brittle]:
//   sigma_n_eff = (1 - lambda_p) * 0.5 * rho * g * z_brittle
// (Byerlee 1978; Brace & Kohlstedt 1980; Moresi & Solomatov 1998; Tackley 2000 ~40-60 MPa mobile-lid yield stress;
// Turcotte & Schubert 2014 Ch. 8).
inline constexpr double defaultBrittleCrustReferenceDepthMeters = 15.0e3;
inline constexpr double defaultEffectiveOverburdenStressFactor = 0.25;

// Reference deformable crustal thickness [m] (~50 km continental/orogenic crust; Turcotte & Schubert 2014 Ch. 3)
// so lateral tectonic shortening and Poiseuille flexural spreading balance at realistic Earth-scale mountain belts.
inline constexpr double defaultDeformableCrustThicknessMeters = 50.0e3;

// Minimum horizontal strain-rate threshold [1/s] below which tectonic fault classification remains quiescent.
inline constexpr double defaultMinimumTectonicStrainRatePerSecond = 1.0e-18;

// Dimensionless ratio |div(v_h)| / shearStrainRate separating thrust/normal faulting from strike-slip faulting.
// Pure uniaxial shortening/extension has ratio 2.0; pure shear has ratio 0.0 (Anderson 1905).
inline constexpr double defaultAndersonDivergenceToShearRatio = 0.5;

// Fraction of asthenospheric lateral speed coupled into solid lithospheric shortening/extension across yielded margins.
inline constexpr double defaultBasalCrustalCouplingEfficiency = 0.15;

// Viscous channel lubrication factor (12 for Poiseuille sheet flow) governing gravitational flexural spreading
// of crustal thickness contrasts (Turcotte & Schubert 2014 Ch. 3 & Ch. 6).
inline constexpr double defaultFlexuralSpreadingLubricationFactor = 12.0;

// Conservative discrete maximum principle cap per edge for flexural topographic diffusion on degree-6 Voronoi meshes.
inline constexpr double defaultFlexuralEdgeRelaxationCap = 1.0 / 12.0;
inline constexpr double defaultMaximumCrustalCourantNumber = 0.40;
inline constexpr std::uint32_t defaultMaximumCrustalSubsteps = 8U;

// McKenzie (1984) Kozeny-Carman porous permeability geometric factor and effective dike-to-column area resistance.
// See docs/credits.md#mantle-convection-and-crustal-tectonics-v6.
inline constexpr double defaultKozenyCarmanPermeabilityDenominator = 1000.0;
inline constexpr double defaultLithosphericDikeResistanceFactor = 1.0e4;

// Upper bounds on per-step conservative volcanic melt ascent and volcanic shield edifice mass retention.
inline constexpr double defaultMaximumVolcanicSurfaceExchangeFraction = 0.45;
inline constexpr double defaultMaximumVolcanicSourceMeltExtractionFraction = 0.50;
inline constexpr double defaultVolcanicShieldRetentionFraction = 0.002;

// Persistent lithospheric brittle plastic strain weakening and long-timescale thermal/isostatic memory constants
// (Lavier et al. 2000; Tackley 2000; Bercovici & Ricard 2014; Turcotte & Schubert 2014 Ch. 4 & Ch. 6).
inline constexpr double defaultPlasticStrainWeakeningReference = 0.05;
inline constexpr double defaultMaximumPlasticWeakeningFraction = 0.40;
inline constexpr double defaultMaximumAccumulatedPlasticStrain = 10.0;
inline constexpr double defaultPlasticStrainHealingTimescaleYears = 500.0e6;
inline constexpr double defaultMorphologyIsostaticRelaxationTimescaleYears = 1'500.0e6;
inline constexpr double defaultVolcanicVentCoolingTimescaleYears = 50.0e3;

// Strict conservation tolerances matching planetary simulation contracts.
inline constexpr double defaultTectonicsSpeciesMassRelativeTolerance = 1.0e-13;
inline constexpr double defaultTectonicsEnergyBalanceRelativeTolerance = 1.0e-10;

} // namespace derivean::simulation::crustalTectonics
