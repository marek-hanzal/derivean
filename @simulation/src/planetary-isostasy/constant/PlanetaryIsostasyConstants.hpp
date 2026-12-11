#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <cstddef>

namespace derivean::simulation::planetaryIsostasy {

// Airy + Pratt lithospheric isostasy, convective dynamic topography, subduction trench elastic flexure,
// and asthenospheric viscoelastic relaxation constants. Measured / literature physical values (Section 1)
// and DeRivean continuum-closure parameters (Section 2) are separated explicitly. Full bibliography in docs/credits.md.

// --- 1. Measured & Literature Geodynamic Parameters ---

// Asthenospheric viscoelastic isostatic rebound timescale (Turcotte & Schubert 2014 Ch. 6 §6.10; Peltier 2004:
// glacial and lithospheric isostatic adjustment timescales ~5-30 kyr on Earth; 20 kyr continental/regional scale).
inline constexpr double isostaticRelaxationTimescaleSeconds = 20'000.0 * chronology::secondsPerJulianYear;

// Oceanic elastic lithosphere flexural parameter alpha_flex = (4 * D / (rho_m * g))^(1/4) at deep trenches
// (Turcotte & Schubert 2014 Ch. 3 §3.16, Table 3.1: Mariana/Bonin/Tonga ~65-85 km).
inline constexpr double subductionTrenchFlexuralParameterMeters = 70'000.0;

// Upper-mantle convective buoyancy shell thickness (PREM 670 km transition zone; Dziewonski & Anderson 1981).
inline constexpr double upperMantleDynamicTopographyDepthMeters = 670'000.0;

// --- 2. DeRivean Continuum Closures & Hypsometric Binning ---

// Spherical dynamic topography admittance kernel G(l) relating depth-averaged upper-mantle thermal buoyancy
// alpha * H_upper * (T_u - T_mean) to surface dynamic swell/depression (Hager et al. 1985; Ricard et al. 1993:
// ~0.2-0.4 effective admittance yielding ~+/-500-900 m convective topography on Earth).
inline constexpr double dynamicTopographyAdmittanceFactor = 0.25;

// Smooth C1 solid-mantle viscous-stress support ramp as the magma ocean cools below rheological lockup
// (phi = 0.40 -> 0.25): inviscid liquid magma supports zero viscous dynamic topography, ramping smoothly to 1.0
// as solid-state mantle convection develops.
inline constexpr double dynamicTopographyFullSupportMeltFraction = 0.25;

// Subduction trench vertical flexural load multiplier relative to transmitted horizontal slab pull
// (Conrad & Hager 1999; Turcotte & Schubert 2014 §3.16: vertical bending/shear load V_0 ~ 2.0 * F_sp_transmitted,
// ~30% of raw slab buoyancy, with an elastic yield ceiling of 4.5 km dry depression on ultra-fine meshes).
inline constexpr double subductionTrenchFlexuralLoadMultiplier = 2.0;
inline constexpr double maximumTrenchFlexuralDepressionMeters = 4'500.0;

// Exact zero-gravity cutoff below which no hydrostatic buoyancy balance exists.
inline constexpr double minimumSurfaceGravityForIsostasyMetersPerSecondSquared = 1.0e-6;

// Exponential relaxation saturation threshold: exp(-40) < 4.3e-18 < binary64 machine epsilon.
inline constexpr double isostaticRelaxationEquilibriumExponentCutoff = 40.0;

// Area-weighted planetary hypsometry histogram (16 bins of 1 km width spanning -8 km to +8 km,
// clamping extreme tails into the outer bins so area fractions sum identically to 1.0).
inline constexpr std::size_t hypsometricHistogramBinCount = 16U;
inline constexpr double hypsometricHistogramMinimumMeters = -8'000.0;
inline constexpr double hypsometricHistogramBinWidthMeters = 1'000.0;

} // namespace derivean::simulation::planetaryIsostasy
