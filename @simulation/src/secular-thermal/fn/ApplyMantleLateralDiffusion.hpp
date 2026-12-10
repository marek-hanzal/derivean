#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Conservative lateral Fourier + Prandtl eddy thermal diffusion across orthogonal SCVT edges.
// Uses fused explicit sweeps when Fourier number <= 6 * Courant limit and falls back to
// implicit flux-form Helmholtz diffusion with exact conservative min/max flux limiting for large steps.
// Returns false on invalid/non-finite inputs without mutating enthalpies.
[[nodiscard]] bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid,
    double diffusionLengthSquaredMetersSquared,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    MantleConvectionWorkspace& workspace
) noexcept;

} // namespace derivean::simulation::secularThermal
