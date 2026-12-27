#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <cstdint>

namespace derivean::simulation::columnFlexure {

// Thin-plate spherical elastic lithospheric flexure parameters (Turcotte & Schubert 2014 Ch. 3; Watts 2001;
// Burov & Diament 1995; Beaumont 1981; Caldwell et al. 1976; Weissel & Karner 1989; Zhong & Gurnis 1994;
// Turcotte, Willemann, Haxby & Norberry 1981; docs/credits.md).
inline constexpr double flexureYoungModulusPascals = columnFracture::lithosphereYoungModulusPascals;
inline constexpr double flexurePoissonRatio = 1.0 / 3.0;
inline constexpr double flexuralRigidityPrefactorPascals =
    flexureYoungModulusPascals / (12.0 * (1.0 - flexurePoissonRatio * flexurePoissonRatio));

// Mechanical elastic-core controlling isotherms (Watts 2001: ~450 C hydrated oceanic olivine elastic core; Burov &
// Diament 1995: dry depleted cratonic lithospheric mantle stays elastic to ~650 C = 923.15 K; Mackwell, Zimmerman &
// Kohlstedt 1998; Sandwell & Schubert 1992: anhydrous desiccated planetary lithosphere such as Venus/Moon/Mars stays
// elastic to ~700 C = 973.15 K; continental upper-crust quartz BDT is owned by ColumnIsostasy.hpp).
inline constexpr double oceanicElasticIsothermKelvin = 723.15;
inline constexpr double dryCratonicKeelElasticIsothermBoostKelvin = 200.0;
inline constexpr double dryPlanetaryLithosphereElasticIsothermBoostKelvin = 250.0;

inline constexpr double continentalFlexureBlendThicknessMeters = 5'000.0;
inline constexpr double mohoMechanicalDecouplingMidpointKelvin = 773.15;
inline constexpr double mohoMechanicalDecouplingWidthKelvin = 75.0;
inline constexpr double maximumEffectiveElasticThicknessMeters = 80'000.0;

// Residual bending rigidity across fully fractured (D = 1) plate boundaries, realizing the broken-plate
// free-bending-moment boundary condition at trenches (Caldwell et al. 1976) and rifts (Weissel & Karner 1989).
inline constexpr double minimumFlexuralDamageRigidityFactor = columnFracture::residualFracturedStiffnessFraction;

// Reference viscoelastic Maxwell flexural relaxation timescale tau_flex for mature 30 km elastic lithosphere
// (Beaumont 1981; Watts 2001 Ch. 6: tens-of-Myr lithospheric viscoelastic relaxation), scaling linearly with
// elastic thickness tau_flex(T_e) = tau_ref * (T_e / T_e,ref) * (1 - meltMobility) (~3 Myr ridges, ~15 Myr hot
// orogens/rifts, ~30 Myr mature ocean, ~60-80 Myr cold cratonic shields).
inline constexpr double referenceFlexuralRelaxationTimescaleSeconds = 30.0e6 * chronology::secondsPerJulianYear;
inline constexpr double referenceRelaxationElasticThicknessMeters = 30'000.0;
// Asthenospheric viscous flexural adjustment timescale tau_asthen = 4 * pi * eta_a / (rho_m * g * lambda) ~ 5 kyr
// for upper-mantle viscosity eta_a ~ 5e20 Pa*s and flexural wavelength lambda ~ 300 km (Cathles 1975 Ch. III;
// Watts 2001 Ch. 5-6; Turcotte & Schubert 2014 Ch. 6): prevents unphysical sub-hour flexural jumping while relaxing
// identically to static equilibrium (exp(-dt/tau) == 0) on all >= 1 Myr deep-time steps.
inline constexpr double asthenosphericFlexuralRelaxationTimescaleSeconds = 5'000.0 * chronology::secondsPerJulianYear;
inline constexpr double quasiStaticFlexuralPreservationRatio = 1.0e-5;

// Peak brittle-ductile intact-plate outer-fiber flexural yield stress sigma_y,bend = 500 MPa (Goetze & Evans 1979
// Fig. 5: 400-700 MPa peak bending stress in cold intact lithosphere; McNutt 1984; Burov & Diament 1995): caps
// unphysical multi-GPa elastic bending spikes at sharp collision hinges via continuous elastic-perfectly-plastic
// curvature saturation D_eff = D * min(1, sigma_y,bend / sigma_bend).
inline constexpr double lithosphericFlexuralYieldStressPascals = 500.0e6;

// Subduction trench vertical hinge load & seaward slab-bending moment coupling (Zhong & Gurnis 1994; Turcotte &
// Schubert 2014 Ch. 3; Caldwell et al. 1976; Conrad & Lithgow-Bertelloni 2002; Goetze & Evans 1979; McNutt & Menard
// 1982): vertical hinge shear load V_0 equals 2.5x the horizontal transmitted slab-pull force (20% of raw upper-mantle
// slab negative buoyancy -> ~2-6e12 N/m on mature slabs), paired with bending moment M_0 = min(0.75 * alpha * V_0,
// 0.25 * sigma_y,trench * T_e^2) strictly bounded by the full elastic-plastic plate collapse moment (~1.0e17 N at
// T_e = 30 km) and distributed across a resolution-independent flexural neighborhood of width 0.50 * alpha so trench
// depth (~2-3 km dry) and outer rise (+150..+300 m) converge cleanly across L4..L7. The trench collapse yield stress
// sigma_y,trench = 450 MPa is slightly lower than the 500 MPa intact-plate outer-fiber limit above to account for
// outer-rise normal faulting and bending-hinge weakening in heavily flexed subducting plates (McNutt & Menard 1982).
inline constexpr double trenchVerticalToHorizontalSlabForceRatio = 2.5;
inline constexpr double trenchBendingMomentFlexuralLengthFraction = 0.75;
inline constexpr double trenchPlasticBendingYieldStressPascals = 450.0e6;
inline constexpr double trenchShearSupportFlexuralLengthFraction = 0.50;
inline constexpr double trenchMomentMinimumCellSpacingFraction = 0.50;
inline constexpr double trenchSupportGaussianCutoffSigmas = 3.0;
inline constexpr double trenchSupportMinimumCellSpacingMultiple = 1.25;
inline constexpr double trenchOuterRiseContinentalSuppressionScaleMeters = 10'000.0;
// Grazing-stencil dipole variance floor (0.25 * sigma_M)^2 preventing 500x force spikes when seaward neighbors sit
// nearly collinear with the trench strike line, while remaining exact to machine precision on all well-posed stencils.
inline constexpr double trenchMomentMinimumVarianceSigmaSquaredFraction = 0.0625;
// Multi-row parallel trench deduplication window so adjacent convergent rows stacked cross-strike do not stack 2x-3x
// vertical slab shear while leaving every 1-cell-wide trench row untouched (multiplicity == 1.0).
inline constexpr double trenchMultiRowDirectionAlignmentThreshold = 0.5;
inline constexpr double trenchMultiRowStrikeWindowLowerCellFraction = 0.35;
inline constexpr double trenchMultiRowStrikeWindowUpperCellFraction = 0.70;
inline constexpr double trenchMultiRowMaximumCrossStrikeCellMultiple = 2.5;
// Smooth transition depth [m] from dry mantle restoring stiffness rho_m * g to submarine restoring stiffness
// (rho_m - rho_w) * g (Watts 2001 Ch. 3 Eq. 3.12; docs/credits.md).
inline constexpr double submarineFlexureTransitionDepthMeters = 1.0;

// Matrix-free SPD biharmonic Jacobi-PCG solver bounds (condition number kappa ~ 10 on L6 -> ~15-25 iters).
inline constexpr std::uint32_t maximumFlexureSolverIterations = 240U;
inline constexpr double flexureSolverRelativeTolerance = 1.0e-5;

} // namespace derivean::simulation::columnFlexure
