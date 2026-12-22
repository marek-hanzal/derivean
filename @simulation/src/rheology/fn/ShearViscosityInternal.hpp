#pragma once

namespace derivean::simulation::rheology::detail {

// Smooth error-function log-viscosity jump across a high-pressure crystal-structure phase transition
// (e.g. ringwoodite -> bridgmanite + ferropericlase near 23.5 GPa / 660 km; Hager 1984; Bunge et al. 1996).
[[nodiscard]] double computeHighPressureCreepLogMultiplier(double pressurePascals, double transitionPressurePascals,
                                                           double transitionWidthPascals,
                                                           double viscosityMultiplier) noexcept;

} // namespace derivean::simulation::rheology::detail
