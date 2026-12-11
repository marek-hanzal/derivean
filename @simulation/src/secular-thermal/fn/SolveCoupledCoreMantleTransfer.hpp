#pragma once

#include "gravity/constant/StandardGravity.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Solves the implicit backward-Euler coupled bidirectional core-mantle thermal transfer across all SCVT cells:
//   E_core(T_CMB_next) + dt * sum_i A_i * q_i(T_CMB_next, T_base_i_next) = E_core(T_CMB_prev)
// where each cell independently satisfies the 2nd law of thermodynamics at end-of-step:
//   q_i > 0 ==> T_base_i_next < T_CMB_next, q_i < 0 ==> T_base_i_next > T_CMB_next, and q_i == 0 at equilibrium.
// Writes converged per-cell surface-projected core heat fluxes [W/m^2] into coreFluxesOut and
// returns total energy extracted from the iron core [J].
// scratchPreCoreTemperaturesKelvin is read on entry as an optional warm-start guess (0.0 falls back
// safely to midpoint search) and overwritten with exact pre-core temperatures.
[[nodiscard]] double solveCoupledCoreMantleTransferJoules(
    double initialCoreTemperatureKelvin, double initialCoreEnthalpyJoules,
    std::span<const double> preCoreMantleEnthalpiesJoulesPerSquareMeter, std::span<const double> cellMeltFractions,
    std::span<const double> cellAreasSquareMeters, double mantleColumnMassKilogramsPerSquareMeter,
    double coreToSurfaceAreaRatio, double stepDeltaSeconds, std::span<double> scratchPreCoreTemperaturesKelvin,
    std::span<double> coreFluxesOut,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::secularThermal
