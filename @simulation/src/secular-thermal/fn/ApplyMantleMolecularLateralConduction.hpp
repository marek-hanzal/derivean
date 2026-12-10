#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative Fourier molecular lateral thermal conduction using true layer temperature gradients
// J_ij = kappa_mol * (m_layer * c_p) * (L_e / d_e) * (T_i - T_j) * dt so latent heat in the mush interval
// never inflates molecular thermal conductivity above k_m = 4 W/(m*K).
// Validates all inputs before mutating state; returns false without partial writes on invalid inputs.
[[nodiscard]] bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid,
    double stepDeltaSeconds,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut,
    MantleConvectionWorkspace& workspace
) noexcept;

} // namespace derivean::simulation::secularThermal
