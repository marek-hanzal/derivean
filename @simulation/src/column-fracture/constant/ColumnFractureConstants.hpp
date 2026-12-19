#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <cmath>
#include <cstdint>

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

// Linear thermal expansion coefficient alpha_L = alpha_V / 3 from credited basalt EOS (2.8e-5 / 3 K^-1).
inline constexpr double linearThermalExpansionPerKelvin =
    thermodynamics::basaltEquationOfState.thermalExpansionCoefficientPerKelvin / 3.0;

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
inline constexpr double maximumDamageValue = 0.999;

// Converged staggered fracture-cascade parameters (scales 1D crack-tip batch as sqrt(edgeCount) ~ 1/dx).
inline constexpr std::uint32_t maximumFractureCascadePasses = 6U;
inline constexpr std::uint32_t maximumMembraneSolverIterations = 120U;
inline constexpr double membraneSolverCascadeTolerance = 5.0e-4;
inline constexpr double membraneSolverFinalTolerance = 1.0e-4;
inline constexpr double fractureLocalizationBandFraction = 0.90;
inline constexpr double oneDimensionalCrackBatchFactor = 0.65;

// Thermally activated lithospheric damage healing reconciled with docs/credits.md (Bercovici & Ricard 2012, 2014):
// 35 Myr at 940 K, activation energy 180 kJ/mol, with Zener grain-growth pinning factor Z(D) = (1 - 0.9 D^3)^2.
inline constexpr double referenceDamageHealingTemperatureKelvin = 940.0;
inline constexpr double referenceDamageHealingTimescaleSeconds = 35.0e6 * chronology::secondsPerJulianYear;
inline constexpr double damageHealingActivationEnergyJoulesPerMole = 1.80e5;
inline constexpr double zenerPinningCoefficient = 0.90;

} // namespace derivean::simulation::columnFracture
