#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative Prandtl eddy lateral enthalpy diffusion across orthogonal SCVT edges
// (explicit sub-cycling for low Fourier numbers, verified-residual implicit Helmholtz with
// exact conservative bound projection for stiff Fourier numbers).
// Validates all inputs and solves both layers atomically before committing; returns false on failure.
[[nodiscard]] bool applyConservativeMantleLateralDiffusion(const sphere::VoronoiSphereGrid& grid,
                                                           double diffusionLengthSquaredMetersSquared,
                                                           std::span<double> upperMantleEnthalpiesInOut,
                                                           std::span<double> lowerMantleEnthalpiesInOut,
                                                           MantleConvectionWorkspace& workspace) noexcept;

} // namespace derivean::simulation::secularThermal
