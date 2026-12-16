#pragma once

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

// Minimum horizontal strain-rate threshold [1/s] below which tectonic fault classification remains quiescent.
inline constexpr double defaultMinimumTectonicStrainRatePerSecond = 1.0e-18;

// Dimensionless ratio |div(v_h)| / shearStrainRate separating thrust/normal faulting from strike-slip faulting.
// Pure uniaxial shortening/extension has ratio 2.0; pure shear has ratio 0.0 (Anderson 1905).
inline constexpr double defaultAndersonDivergenceToShearRatio = 0.5;

// Viscous channel lubrication factor (12 for Poiseuille sheet flow) governing Bingham critical-taper
// gravitational spreading of over-steepened topography above lithospheric yield (Rey et al. 2001).
inline constexpr double defaultFlexuralSpreadingLubricationFactor = 12.0;

// CFL-safe crustal transport substep limits; high runaway-safety ceiling eliminates silent velocity throttling.
inline constexpr double defaultMaximumCrustalCourantNumber = 0.40;
inline constexpr std::uint32_t defaultMaximumCrustalSubsteps = 512U;

// McKenzie (1984) Kozeny-Carman porous permeability geometric factor and effective dike-to-column area resistance
// accounting for 1-3 mm mantle olivine grain scale vs. magma-ocean droplet diameter and localized conduit area.
// See docs/credits.md#mantle-convection-and-crustal-tectonics-v6.
inline constexpr double defaultKozenyCarmanPermeabilityDenominator = 1000.0;
inline constexpr double defaultLithosphericDikeResistanceFactor = 8.0e5;

// Per-substep stability bounds on conservative volcanic melt ascent; basal return derives from local Airy isostasy.
inline constexpr double defaultMaximumVolcanicSurfaceExchangeFraction = 0.45;
inline constexpr double defaultMaximumVolcanicSourceMeltExtractionFraction = 0.50;

// Minimum local cell volume retention fraction preserving strictly positive mass/volume for EOS recovery.
inline constexpr double defaultMinimumLocalCellVolumeRetentionFraction = 0.05;

// Characteristic basalt flow thickness [m] for smooth thermal vent heating onset without zero-flux jumps.
inline constexpr double defaultMinimumThermalVentDepositMeters = 0.05;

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
