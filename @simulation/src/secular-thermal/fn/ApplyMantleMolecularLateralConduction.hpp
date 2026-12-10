#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative spherical-shell Fourier molecular lateral thermal conduction using true layer temperature
// gradients: J_ij = (k_m * H_layer) * (L_e / d_e) * (T_i - T_j) * dt with k_m = 4.0 W/(m*K) so latent heat in the
// mush interval never inflates molecular thermal conductivity. Explicit stability subcycles use each shell's true
// sensible diffusivity kappa_layer = (k_m * H_layer) / (m_layer * c_p).
// Validates all inputs before mutating state; returns false without partial writes on invalid inputs.
[[nodiscard]] bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, MantleConvectionWorkspace& workspace) noexcept;

} // namespace derivean::simulation::secularThermal
