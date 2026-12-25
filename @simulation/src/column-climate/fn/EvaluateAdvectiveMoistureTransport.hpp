#pragma once

#include "column-climate/schema/AtmosphericMoistureTransportResult.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Solves the steady-state finite-volume 2D spherical atmospheric moisture advection-diffusion PDE over active
// sub-boiling columns as an exact column-diagonally-dominant M-matrix system via solveSparseVoronoiLinearSystem:
//   sum_{e in d_i} s_{i,e} * L_e * [ K_moist * (W_i - W_j)/d_e + max(u_{n,e}, 0)*W_i + min(u_{n,e}, 0)*W_j ]
//       + A_i * lambda_precip[i] * W_i = A_i * E_i
// driven by lower-tropospheric moisture winds (0.55 * u_10), 2D vector orographic uplift and leeward Foehn descent
// suppression (Smith & Barstad 2004; Roe 2005), finite-volume wind convergence with mild Hadley/Ferrel overturning
// (Trenberth 1998), and thermal-advection condensation / cold-current coastal desert drying (Gill 1982; Hartmann 2016).
// Guarantees strict non-negativity (W_i >= 0), exact global water mass conservation (< 1e-14), isotropic screened-
// Helmholtz reduction in uniformInsolationControl, and bitwise 1T == NT replay determinism.
[[nodiscard]] AtmosphericMoistureTransportResult evaluateAdvectiveMoistureTransport(
    const planetColumns::PlanetColumns& columns, const TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const double> bedrockElevationMeters, std::span<const std::uint8_t> subBoilingMask,
    std::span<const double> evaporativeMassFluxKilogramsPerSquareMeterPerSecond, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnClimate
