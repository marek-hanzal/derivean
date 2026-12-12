#pragma once

#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"

#include <optional>

namespace derivean::simulation::impact {

[[nodiscard]] std::optional<ImpactBudget> mergerEnergy(const formation::PreImpactState& contact) noexcept;

} // namespace derivean::simulation::impact
