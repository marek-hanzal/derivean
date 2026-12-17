#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::mantleConvection {

// Stokes diapir/plume drag coefficient (18 for spherical plume/slab diameter scale; Turcotte & Schubert 2014 Ch. 6).
// See docs/credits.md#mantle-convection-and-crustal-tectonics-v6.
inline constexpr double defaultStokesConvectionDragCoefficient = 18.0;

// Resolution-independent characteristic convective length scale as a fraction of the planetary radial span
// (meanSurfaceRadius - coreInnerRadius), matching whole-mantle convective depth (~2,400-2,890 km on Earth;
// Bunge, Richards & Baumgardner 1996; Zhong et al. 2000).
inline constexpr double defaultConvectiveLengthFraction = 0.40;

// Brinkman-Stokes horizontal viscous-shear coupling length as a fraction of mean planetary surface radius
// (Brinkman 1947; Bunge et al. 1996; Zhong et al. 2000): filtering shell buoyancy via SPD
// (I - L_visc^2 * laplacian_S) b_eff = b_raw introduces Stokes horizontal viscous dissipation ~ l(l+1),
// preserving sharp ~950 km mantle plumes and linear slab downwellings while suppressing grid-scale Darcy chatter.
inline constexpr double defaultViscousShearCouplingLengthFraction = 0.15;
inline constexpr double defaultViscousShearFilterRelativeTolerance = 1.0e-8;
inline constexpr std::uint32_t defaultMaximumViscousShearFilterIterations = 128U;

// Critical Rayleigh number for rigid-boundary Rayleigh-Benard thermal convection (Chandrasekhar 1961;
// Turcotte & Schubert 2014 Ch. 6 Eq. 6.271) and boundary-layer velocity scaling (Turcotte & Schubert 2014 Ch. 6
// Eqs. 6.362, 6.369) with effective model prefactor c_u = 0.15 calibrated for whole-mantle spherical-shell Darcy
// projection: K_global = min(d_max^2 / C_s, c_u * D_mantle^2 * Ra_mantle^(-1/3)) yields global velocity
// u ~ c_u * (kappa / D) * Ra^(2/3) while local Darcy mobility scales strictly as eta_face^(-1).
inline constexpr double criticalRayleighNumberRigidBoundaries = 1707.762;
inline constexpr double boundaryLayerConvectionVelocityPrefactor = 0.15;
inline constexpr double defaultBoundaryLayerReferenceTemperatureContrastKelvin = 1000.0;

// Numerical conditioning bounds [Pa*s] for the solid-state Stokes pressure projection (8 orders of magnitude).
// Physical cell viscosities are evaluated from data-driven Karato & Wu (1993) pressure-temperature creep;
// cells hitting either bound are counted explicitly in MantleConvectionLedger.
inline constexpr double defaultMinimumCreepingViscosityPascalSeconds = 1.0e18;
inline constexpr double defaultMaximumCreepingViscosityPascalSeconds = 1.0e26;

// Reference thermal temperature contrast [K] defining the dimensionless chemical buoyancy stability ratio
// B_f = Delta_rho_chemical / (rho * alpha * Delta_T_ref) across stratified chemical interfaces (Tackley 2000).
inline constexpr double defaultChemicalStratificationReferenceContrastKelvin = 1000.0;
inline constexpr double defaultCriticalChemicalBuoyancyRatio = 1.0;

// CFL-safe conservative advection limits preserving strict positivity and monotonicity.
// High runaway-safety substep ceiling avoids silent global velocity throttling; any clipping is logged in the ledger.
inline constexpr double defaultTargetAdvectionCourantNumber = 0.40;
inline constexpr double defaultMaximumAdvectionCourantNumber = 0.45;
inline constexpr std::uint32_t defaultMaximumAdvectionSubsteps = 512U;

// Strictly diagonally dominant SPD pressure-projection block-Jacobi PCG solver tolerances.
inline constexpr double defaultPressureGaugeRegularization = 1.0e-11;
inline constexpr double defaultPressureRelativeTolerance = 1.0e-10;
inline constexpr std::uint32_t defaultMaximumPressureSolverIterations = 1500U;

// Strict conservation verification tolerances matching radial-mechanics and thermal-evolution contracts.
inline constexpr double defaultConvectionSpeciesMassRelativeTolerance = 1.0e-13;
inline constexpr double defaultConvectionEnergyBalanceRelativeTolerance = 1.0e-10;

// Fixed worker chunk size for bit-identical multi-threaded pressure projection.
inline constexpr std::size_t convectionParallelCellChunkSize = 256U;

} // namespace derivean::simulation::mantleConvection
