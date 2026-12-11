#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies mass-consistent two-layer Boussinesq upwind advection with per-cell upper-mantle column masses and internal
// Courant sub-cycling (exact enthalpy and optional radiogenic HPE conservation + strict discrete positivity).
[[nodiscard]] bool applyConservativeMantleUpwindAdvection(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, std::span<const double> upperMantleColumnMasses,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut = {},
    std::span<double> lowerMantleRadiogenicMassesInOut = {}) noexcept;

} // namespace derivean::simulation::secularThermal
