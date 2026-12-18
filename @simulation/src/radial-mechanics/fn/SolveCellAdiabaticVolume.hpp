#pragma once

#include "thermodynamics/schema/BoundComposition.hpp"

namespace derivean::simulation::radialMechanics {

struct AdiabaticCellSolution {
    double volumeCubicMeters = 0.0;
    double internalEnergyJoules = 0.0;
    double adiabaticEnthalpyWorkJoules = 0.0;
    bool energyFloorClamped = false;
};

// Integrates the exact closed-cell adiabatic thermal enthalpy change across pressure [P_prev -> P_target]:
//   dH_th / dP = T(P, H_th) * sum_k m_k * (dv_k / dT)_P
// where H_th = sum_k m_k * (c_{p,k} * T + L_k * phi_k), then evaluates V = V_EOS(composition, P_target, H_th).
// Properties:
// - Isobaric heating (P_target == P_prev) gives dH_th == 0 identically (zero spurious isobaric c_p inflation).
// - Pure-solid and pure-liquid paths integrate analytically in O(1), matching the Maxwell EOS isentrope to 1e-15.
// - Melting-band crossings use symmetric implicit midpoint quadrature (reversible to < 1e-13, strictly positive H_th).
[[nodiscard]] AdiabaticCellSolution solveCellAdiabaticVolume(const thermodynamics::BoundComposition& composition,
                                                             double previousPressurePascals,
                                                             double previousInternalEnergyJoules,
                                                             double targetPressurePascals);

} // namespace derivean::simulation::radialMechanics
