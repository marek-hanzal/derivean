#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

namespace derivean::simulation::columnFracture {

// Intentional simplification (replaces strain-rate-dependent intersection of Byerlee friction and ductile power-law
// creep): fixed 873 K (600 C) brittle-ductile transition isotherm (Kohlstedt, Evans & Mackwell 1995; Turcotte &
// Schubert 2014 Ch. 3).
inline constexpr double brittleDuctileTransitionTemperatureKelvin = 873.0;

// Effective lithospheric Young's modulus from credited basalt bulk modulus K = 75 GPa at Cauchy triangular central-
// force lattice Poisson ratio nu = 1/3: E = 3 * K * (1 - 2 * nu) = K = 75 GPa (Born & Huang 1954; Ostoja-Starzewski
// 2002). Intentional simplification: central-force springs fix nu = 1/3 (real crustal rock nu ~ 0.25-0.28).
inline constexpr double lithosphereYoungModulusPascals =
    thermodynamics::basaltEquationOfState.referenceBulkModulusPascals;

// Biaxial plane-stress factor 1 / (1 - nu) = 3 / 2 for Cauchy-Born 2D triangular elastic lattice (nu = 1/3).
inline constexpr double biaxialMembraneFactor = 1.5;

// Rock brittle cohesion and internal friction from credited Byerlee (1978) basalt EOS (20 MPa, mu = 0.60).
inline constexpr double intactRockCohesionPascals = thermodynamics::basaltEquationOfState.cohesionPascals;
inline constexpr double rockInternalFrictionCoefficient =
    thermodynamics::basaltEquationOfState.internalFrictionCoefficient;

// Intentional simplification (replaces full 3D flexural shell-curvature radial-tangential coupling of Turcotte 1974
// Membrane Tectonics and time-dependent Elsasser 1969 asthenospheric creep): dt-independent spherical membrane
// stress-transfer length l_shell = 0.40 * R_planet (~2,550 km on Earth, matching tectonic plate width).
// Produces a strictly dt-independent, well-conditioned SPD static equilibrium in Slice 2 before Slice 3 adds dynamic
// asthenospheric plate velocity.
inline constexpr double membraneTransferLengthRadiusFraction = 0.40;

// Phase-field / Francfort-Marigo quadratic stiffness degradation floor s(D) = (1 - D)^2 * (1 - s_min) + s_min
// (Bourdin, Francfort & Marigo 2008). Intentional simplification: 1% residual stiffness preserves SPD matrix
// invertibility across fully ruptured plate boundaries (replacing discontinuous contact/open-crack remeshing).
inline constexpr double residualFracturedStiffnessFraction = 0.01;
inline constexpr double maximumDamageValue = planetColumns::maximumBrittleDamageValue;

// Thermally activated lithospheric damage healing reconciled with Bercovici & Ricard (2012, 2014) and docs/credits.md:
// 18 Myr base healing at 940 K (E_h = 180 kJ/mol) with Zener grain-growth pinning Z(D) = (1 - 0.50 D^3)^2 (4.0x
// slowdown at D = 0.999 -> ~72 Myr dormant shear-zone inheritance while abandoned oceanic cracks heal cleanly
// instead of persisting across entire ocean basins).
inline constexpr double referenceDamageHealingTemperatureKelvin = 940.0;
inline constexpr double referenceDamageHealingTimescaleSeconds = 18.0e6 * chronology::secondsPerJulianYear;
inline constexpr double damageHealingActivationEnergyJoulesPerMole = 1.80e5;
inline constexpr double zenerPinningCoefficient = 0.50;

} // namespace derivean::simulation::columnFracture
