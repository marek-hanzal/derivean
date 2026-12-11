#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetaryIsostasy {

// Airy + Pratt lithospheric isostasy, convective dynamic topography, conservative screened-Helmholtz subduction
// trench flexural-envelope surrogate, and gravity-scaled asthenospheric viscoelastic relaxation constants.
// Measured / literature physical values (Section 1) and DeRivean continuum-closure / numerical parameters (Section 2)
// are separated explicitly. Full bibliography in docs/credits.md.

// --- 1. Measured & Literature Geodynamic Parameters ---

// Reference Earth-gravity (g = g_n) asthenospheric viscoelastic isostatic rebound timescale
// (Turcotte & Schubert 2014 Ch. 6 §6.10 Eq. 6.105; Cathles 1975; Peltier 2004: ~5-30 kyr on Earth;
// scales physically as tau_iso(g) = tau_iso_n * (g_n / g), freezing relief continuously as g -> 0+).
inline constexpr double isostaticRelaxationTimescaleSeconds = 20'000.0 * chronology::secondsPerJulianYear;

// Elastic lithosphere mechanical moduli and oceanic trench effective elastic isotherm governing flexural rigidity
// D = E * T_e^3 / (12 * (1 - nu^2)) and thin spherical-shell flexural parameter alpha_flex = (4 * D / (rho_m * g +
// E * T_e / R^2))^(1/4) (Turcotte & Schubert 2014 Ch. 3 §3.10 & §3.17 Table 3.1; Bodine, Steckler & Watts 1981;
// Watts 2001; Brotchie & Silvester 1969; Turcotte 1974: E ~ 70 GPa, nu ~ 0.25, T_elastic ~ 450-600 C -> 550 C =
// 823.15 K gives T_e ~ 28-38 km and alpha_flex ~ 64-81 km on mature oceanic plates at Earth gravity).
inline constexpr double lithosphereYoungsModulusPascals = 70.0e9;
inline constexpr double lithospherePoissonsRatio = 0.25;
inline constexpr double lithosphereElasticIsothermKelvin = 823.15;

// Upper-mantle convective buoyancy shell thickness (PREM 670 km transition zone; Dziewonski & Anderson 1981).
inline constexpr double upperMantleDynamicTopographyDepthMeters = 670'000.0;

// --- 2. DeRivean Continuum Closures, Solver Tolerances & Hypsometric Binning ---

// Spherical dynamic topography admittance kernel G(l) relating depth-averaged upper-mantle thermal buoyancy
// alpha * H_upper * (T_u - T_mean) to surface dynamic swell/depression (Hager et al. 1985; Ricard et al. 1993:
// ~0.2-0.4 effective admittance yielding ~+/-500-900 m convective topography on Earth).
inline constexpr double dynamicTopographyAdmittanceFactor = 0.25;

// Smooth C1 solid-mantle viscous-stress support ramp as the magma ocean cools below rheological lockup
// (phi = 0.40 -> 0.25): inviscid liquid magma supports zero viscous dynamic topography, ramping smoothly to 1.0
// as solid-state mantle convection develops.
inline constexpr double dynamicTopographyFullSupportMeltFraction = 0.25;

// DeRivean continuum closure mapping transmitted horizontal slab pull to effective vertical trench flexural loading
// (V_0 = 2.0 * F_sp_transmitted, ~30% of raw slab buoyancy, combining vertical trench shear and bending-moment forcing
// informed by Conrad & Hager 1999 and Turcotte & Schubert 2014 Ch. 3 §3.17, where §3.17 treats shear and moment
// separately). Distributed per connected elastic plate by the 2nd-order screened-Helmholtz flexural-envelope surrogate
// (zero outer-rise forebulge on general graphs; for a single boundary load on a homogeneous 1D profile, decay length
// alpha_flex and continuum peak V_0 / (k * alpha_flex) = 1/2 of the 4th-order free-moment broken plate; exact restoring
// force sum A_i * k_i * w_i = -sum V_{0,e} * L_e).
inline constexpr double subductionTrenchFlexuralLoadMultiplier = 2.0;

// Scale-invariant Jacobi-preconditioned Conjugate Gradient stopping criteria and iteration budget for the symmetric
// positive-definite TPFA screened Helmholtz surrogate (Droniou 2014; Hestenes & Stiefel 1952; Higham 2002). Relative
// tolerance 1e-12 is enforced whenever representable; stiff systems that stagnate at the IEEE-754 binary64 backward
// error floor (8 * epsilon * || |A| |x| + |b| ||_2, strictly capped at 1e-6 * ||b||_2) accept their best true-residual
// iterate cleanly, and the final rescaled Pascal output is re-verified against the same bound before committing.
// Iteration budget scales with 4 * cellCount in [4,096, 65,536] (production planetary grids are capped at SCVT L=7,
// alpha / d <= 18; unit-tested through SCVT L=5 and fine 1D strips down to dx = 250 m).
inline constexpr double trenchFlexureHelmholtzRelativeTolerance = 1.0e-12;
inline constexpr double trenchFlexureHelmholtzBackwardErrorFloorMultiplier = 8.0;
inline constexpr std::uint32_t trenchFlexureHelmholtzMinimumMaximumIterations = 4'096U;
inline constexpr std::uint32_t trenchFlexureHelmholtzMaximumIterationsCap = 65'536U;
inline constexpr double trenchFlexureNegativeResidualProjectionLimit = 1.0e-6;

// Exponential relaxation saturation threshold: exp(-40) < 4.3e-18 < binary64 machine epsilon.
inline constexpr double isostaticRelaxationEquilibriumExponentCutoff = 40.0;

// Area-weighted planetary hypsometry histogram (16 bins of 1 km width spanning -8 km to +8 km,
// clamping extreme tails into the outer bins so area fractions sum identically to 1.0).
inline constexpr std::size_t hypsometricHistogramBinCount = 16U;
inline constexpr double hypsometricHistogramMinimumMeters = -8'000.0;
inline constexpr double hypsometricHistogramBinWidthMeters = 1'000.0;

} // namespace derivean::simulation::planetaryIsostasy
