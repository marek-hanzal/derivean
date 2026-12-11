#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative Prandtl eddy lateral diffusion of specific enthalpy (and optional specific radiogenic HPE)
// across orthogonal SCVT edges with per-cell upper-mantle column masses (explicit sub-cycling for low Fourier
// numbers, verified-residual mass-weighted implicit Helmholtz with conservative bound projection for stiff Fourier
// numbers). Solves all fields atomically before committing; returns false on any failure.
[[nodiscard]] bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, double diffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut = {},
    std::span<double> lowerMantleRadiogenicMassesInOut = {}) noexcept;

} // namespace derivean::simulation::secularThermal
