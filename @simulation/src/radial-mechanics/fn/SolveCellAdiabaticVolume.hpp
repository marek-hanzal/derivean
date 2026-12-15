#pragma once

#include "thermodynamics/schema/BoundComposition.hpp"

namespace derivean::simulation::radialMechanics {

struct AdiabaticCellSolution {
    double volumeCubicMeters = 0.0;
    double internalEnergyJoules = 0.0;
};

// Solves the coupled reversible adiabatic hydrostatic cell state:
//   U(V) = max(U_floor, U_old - 0.5 * (P_old + P_target) * (V - V_old))
//   V    = V_EOS(composition, P_target, U(V))
// Because V_EOS increases monotonically with U while U(V) decreases monotonically with V,
// F(V) = V - V_EOS(P_target, U(V)) is strictly increasing and uniquely bracketed by
// [min(V_old, V_EOS(P_target, U_old)), max(V_old, V_EOS(P_target, U_old))].
[[nodiscard]] AdiabaticCellSolution solveCellAdiabaticVolume(const thermodynamics::BoundComposition& composition,
                                                             double previousVolumeCubicMeters,
                                                             double previousPressurePascals,
                                                             double previousInternalEnergyJoules,
                                                             double targetPressurePascals);

// Computes safeguarded trapezoidal reversible pressure-volume internal energy for a realized cell volume.
[[nodiscard]] double computeRealizedAdiabaticInternalEnergy(double previousVolumeCubicMeters,
                                                            double previousPressurePascals,
                                                            double previousInternalEnergyJoules,
                                                            double targetPressurePascals,
                                                            double realizedVolumeCubicMeters) noexcept;

} // namespace derivean::simulation::radialMechanics
