#pragma once

#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"

namespace derivean::simulation::secularThermal {

// Solves the implicit backward-Euler surface radiative skin equation for temperature increment dT:
//   (C_skin / dt) * dT + F_OLR(T_prev + dT) - q_geo(T_prev + dT) - F_solar = 0
// using the single-owner constitutive laws from EvaluateMantleEnthalpy.hpp.
// Returns converged=false on invalid inputs (dt <= 0, NaN) or if residual fails physical flux tolerance.
[[nodiscard]] ImplicitSurfaceSkinSolution solveImplicitSurfaceSkinTemperatureKelvin(
    double previousSurfaceTemperatureKelvin, double mantlePotentialTemperatureKelvin, double mantleMeltFraction,
    double absorbedSolarFluxWattsPerSquareMeter, double maximumAllowableGeothermalFluxWattsPerSquareMeter,
    double stepDeltaSeconds,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::secularThermal
