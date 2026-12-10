#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"

namespace derivean::simulation::secularThermal {

// Labrosse (2015) parabolic solid inner-core radius R_ic(T_CMB) [m].
[[nodiscard]] double computeInnerCoreRadiusMeters(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Solid inner-core mass M_ic(T_CMB) = (4/3) * pi * rho_ic * R_ic^3 [kg].
[[nodiscard]] double computeInnerCoreMassKilograms(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Total iron-core enthalpy E_c(T_CMB) = C_c * T_CMB - L_eff * M_ic(T_CMB) [J].
[[nodiscard]] double computeCoreEnthalpyJoules(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Exact derivative dE_c / dT_CMB >= C_c > 0 [J/K].
[[nodiscard]] double computeCoreEnthalpyDerivativeJoulesPerKelvin(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Exact inversion of computeCoreEnthalpyJoules via safeguarded Newton-bisection.
[[nodiscard]] double invertCoreTemperatureFromEnthalpyKelvin(double coreEnthalpyJoules) noexcept;

// Ratio of core-mantle boundary area (4*pi*R_CMB^2) to actual planetary mesh surface area.
[[nodiscard]] double computeCoreToSurfaceAreaRatio(double planetSurfaceAreaSquareMeters) noexcept;

// Core-mantle boundary heat flux projected to unit planetary surface area [W/m^2]
// so integrating over actual mesh surface area equals 4*pi*R_CMB^2 * q_CMB identically.
[[nodiscard]] double computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
    double coreMantleBoundaryTemperatureKelvin,
    double mantlePotentialTemperatureKelvin,
    double mantleMeltFraction,
    double coreToSurfaceAreaRatio =
        coreMantleBoundarySurfaceAreaSquareMeters /
        (4.0 * 3.14159265358979323846 * planetReferenceRadiusMeters * planetReferenceRadiusMeters),
    double* temperatureJumpDerivativeOut = nullptr
) noexcept;

} // namespace derivean::simulation::secularThermal
