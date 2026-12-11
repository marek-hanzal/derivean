#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative local Prandtl eddy lateral diffusion of specific enthalpy (and optional specific radiogenic HPE)
// across orthogonal SCVT edges using per-edge diffusion lengths l_e^2 = kappa_eddy,e * dt >= 0 and per-cell
// upper-mantle column masses via unified implicit backward-Euler mass-weighted SPD Helmholtz solves. When any edge is
// quiescent, active cells are partitioned into connected components solved and bounded independently so quiescent cells
// stay bit-for-bit invariant and disconnected components never couple. Solves all fields atomically before committing;
// returns false on any failure.
[[nodiscard]] bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut = {},
    std::span<double> lowerMantleRadiogenicMassesInOut = {}) noexcept;

// Uniform-diffusivity convenience overload filling workspace.edgeDiffusionLengthSquaredMetersSquared and delegating
// to the per-edge conservative lateral diffusion solver.
[[nodiscard]] bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, double diffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut = {},
    std::span<double> lowerMantleRadiogenicMassesInOut = {}) noexcept;

} // namespace derivean::simulation::secularThermal
