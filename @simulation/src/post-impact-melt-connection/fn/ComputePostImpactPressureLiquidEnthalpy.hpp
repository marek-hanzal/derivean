#pragma once

#include <optional>

namespace derivean::simulation::postImpact {

// Fully liquid specific enthalpy for the pressure-dependent peridotitic comparison, up to 140 GPa.
[[nodiscard]] std::optional<double> computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(
    double pressurePascals) noexcept;

} // namespace derivean::simulation::postImpact
