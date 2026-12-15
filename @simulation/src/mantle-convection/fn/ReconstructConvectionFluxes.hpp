#pragma once

#include "mantle-convection/fn/SolveConvectionPressure.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::mantleConvection {

// Recovers exact divergence-free anelastic face mass fluxes J_f = rho_f * A_f * v_f^* - G_f * (deltaP_b - deltaP_a)
// from the solved dynamic pressure field and measures the discrete L2 mass-divergence residual.
[[nodiscard]] PressureProjectionSummary reconstructDivergenceFreeFluxes(ConvectionNetwork& network,
                                                                        std::span<const double> dynamicPressurePascals,
                                                                        std::uint32_t solverIterations);

} // namespace derivean::simulation::mantleConvection
