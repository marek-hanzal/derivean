#pragma once

#include "secular-thermal/schema/ImplicitCrustSurfaceSkinInput.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"

namespace derivean::simulation::secularThermal {

// Solves the exact 3-node implicit backward-Euler vertical thermal coupling
// (Upper Mantle <-> Crust Midpoint <-> Radiative Surface Skin) with internal crustal and upper-mantle
// radiogenic sources. Reduces identically to bare-mantle coupling when crustColumnMass <= 0.
[[nodiscard]] ImplicitSurfaceSkinSolution solveImplicitCrustAndSurfaceSkinTemperatureKelvin(
    const ImplicitCrustSurfaceSkinInput& input) noexcept;

} // namespace derivean::simulation::secularThermal
