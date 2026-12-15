#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::mantleConvection {

// Stokes diapir/plume drag coefficient (18 for spherical plume/slab diameter scale; Turcotte & Schubert 2014 Ch. 6).
// See docs/credits.md#mantle-convection-and-crustal-tectonics-v6.
inline constexpr double defaultStokesConvectionDragCoefficient = 18.0;

// Resolution-independent characteristic convective boundary-layer / plume width as a fraction of the
// planetary radial span (meanSurfaceRadius - coreInnerRadius), matching ~550-600 km Earth mantle scale.
inline constexpr double defaultConvectiveLengthFraction = 0.10;

// Quasi-static creeping shear viscosity bounds [Pa*s] in the Tackley (2000) mobile-lid regime separating
// Earth-like convecting asthenosphere (~1e21 Pa*s, ~1-10 cm/yr; Turcotte & Schubert 2014 Ch. 6) from
// subductable mobile lithosphere (~5e22 Pa*s, viscosity contrast 50x).
inline constexpr double defaultMinimumCreepingViscosityPascalSeconds = 1.0e21;
inline constexpr double defaultMaximumCreepingViscosityPascalSeconds = 5.0e22;

// Reference thermal temperature contrast [K] defining the dimensionless chemical buoyancy stability ratio
// B_f = Delta_rho_chemical / (rho * alpha * Delta_T_ref) across stratified chemical interfaces (Tackley 2000).
inline constexpr double defaultChemicalStratificationReferenceContrastKelvin = 1000.0;
inline constexpr double defaultCriticalChemicalBuoyancyRatio = 1.0;

// CFL-safe conservative advection limits preserving strict positivity and monotonicity.
inline constexpr double defaultTargetAdvectionCourantNumber = 0.40;
inline constexpr double defaultMaximumAdvectionCourantNumber = 0.45;
inline constexpr std::uint32_t defaultMaximumAdvectionSubsteps = 8U;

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
