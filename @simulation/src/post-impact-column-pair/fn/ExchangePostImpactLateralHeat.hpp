#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

// Mutates trial shells. The caller publishes the trial only after both vertical solves succeed.
[[nodiscard]] std::optional<double> exchangePostImpactLateralHeat(
    const mixtureCooling::MixtureEnthalpyTable& table, std::span<mixtureRadialCooling::MixtureCoolingShell> west,
    std::span<mixtureRadialCooling::MixtureCoolingShell> east, double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
