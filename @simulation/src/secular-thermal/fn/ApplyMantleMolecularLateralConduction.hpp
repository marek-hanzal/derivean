#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Applies conservative spherical-shell Fourier molecular lateral thermal conduction using true per-cell layer
// temperatures and local upper-mantle shell thickness H_upper(i) = H_upper,0 * (m_upper(i) / m_upper,ref):
// J_ij = (k_m * H_edge) * (L_e / d_e) * (T_i - T_j) * dt with k_m = 4.0 W/(m*K).
// Validates all inputs before mutating state; returns false without partial writes on invalid inputs.
[[nodiscard]] bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, std::span<const double> upperMantleColumnMasses,
    double referenceUpperMantleColumnMassKilogramsPerSquareMeter, double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<double> upperMantleEnthalpiesInOut, std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut, std::span<double> lowerMantleTemperaturesInOut,
    MantleConvectionWorkspace& workspace) noexcept;

} // namespace derivean::simulation::secularThermal
