#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnFracture {

// Brittle-ductile transition isotherm (~600 C = 873 K; Kohlstedt, Evans & Mackwell 1995; Turcotte & Schubert 2014).
inline constexpr double brittleDuctileTransitionTemperatureKelvin = 873.0;

// Effective lithospheric Young's modulus derived from credited basalt bulk modulus K = 75 GPa at Cauchy triangular
// lattice Poisson ratio nu = 1/3: E = 3 * K * (1 - 2 * nu) = K = 75 GPa (Born & Huang 1954; Ostoja-Starzewski 2002).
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

// Asthenospheric viscous coupling layer for Elsasser (1969) membrane stress transfer length scale
// l_E = sqrt(E * H_b * H_asth * dt / eta_asth) (~200 km low-viscosity upper-mantle channel, 1e20 Pa*s).
inline constexpr double asthenosphereChannelThicknessMeters = 200'000.0;
inline constexpr double referenceAsthenosphereViscosityPascalSeconds = 1.0e20;
inline constexpr double minimumEffectiveBasalStepSeconds = 3.15576e12; // 0.1 Myr floor for Day Time stability

// Phase-field / Francfort-Marigo quadratic stiffness degradation floor s(D) = (1 - D)^2 + s_min (Bourdin et al. 2008).
inline constexpr double residualFracturedStiffnessFraction = 0.01;
inline constexpr double damageFullFailureThreshold = 0.98;

// Staggered fracture-cascade limits per simulation step (fast localization with elastic stress-shadow
// re-equilibration).
inline constexpr std::uint32_t maximumFractureCascadePasses = 8U;
inline constexpr std::uint32_t initialPassMembraneSolverIterations = 40U;
inline constexpr std::uint32_t warmStartCascadeSolverIterations = 20U;
inline constexpr double membraneSolverCascadeTolerance = 3.0e-3;
inline constexpr double membraneSolverFinalTolerance = 5.0e-4;
inline constexpr double fractureLocalizationBandFraction = 0.94;
inline constexpr double maximumFracturedEdgeFractionPerPass = 0.008;

// Thermal annealing timescale reference for Bercovici & Ricard (2012, 2014) lithospheric damage healing at 900 K.
inline constexpr double referenceDamageHealingTemperatureKelvin = 900.0;
inline constexpr double referenceDamageHealingTimescaleSeconds = 30.0e6 * 31'557'600.0; // 30 Myr at 900 K

} // namespace derivean::simulation::columnFracture
