#pragma once

namespace derivean::simulation::planetConservation {

// Relative energy conservation gate matching the post-impact cooling test suite (1e-10):
// ~5 orders of magnitude above double-precision implicit-solver rounding (~1e-15) while
// immediately flagging any non-conservative enthalpy transfer or radiative ledger leak.
inline constexpr double relativeEnergyBalanceTolerance = 1.0e-10;

} // namespace derivean::simulation::planetConservation
