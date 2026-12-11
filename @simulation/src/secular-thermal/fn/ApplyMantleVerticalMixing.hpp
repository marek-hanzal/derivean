#pragma once

#include "secular-thermal/schema/SecularThermalConfiguration.hpp"

#include <cstddef>
#include <span>

namespace derivean::simulation::secularThermal {

// Exact implicit 2nd-law backward-Euler vertical thermal (and optional convective HPE) exchange between lower and
// per-cell variable-mass upper mantle: Fourier conduction + supercritical Rayleigh-Benard convection (Rayleigh 1916;
// Malkus & Veronis 1958) + buoyancy-driven magma-ocean turbulent mixing (active only when convection enabled and g >
// 0). Returns false on invalid/non-finite inputs without mutating state.
[[nodiscard]] bool applyConservativeMantleVerticalMixing(
    std::size_t cellCount, const SecularThermalConfiguration& configuration, double stepDeltaSeconds,
    std::span<const double> upperMantleColumnMasses, double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, std::span<double> upperMantleRadiogenicMassesInOut = {},
    std::span<double> lowerMantleRadiogenicMassesInOut = {}) noexcept;

} // namespace derivean::simulation::secularThermal
