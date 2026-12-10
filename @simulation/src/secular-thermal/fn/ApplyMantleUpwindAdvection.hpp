#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies mass-consistent two-layer Boussinesq upwind advection with internal Courant sub-cycling
// (exact enthalpy conservation and strict discrete positivity for arbitrary upper/lower layer masses).
[[nodiscard]] bool applyConservativeMantleUpwindAdvection(
    const sphere::VoronoiSphereGrid& grid,
    double stepDeltaSeconds,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    MantleConvectionWorkspace& workspace
) noexcept;

} // namespace derivean::simulation::secularThermal
