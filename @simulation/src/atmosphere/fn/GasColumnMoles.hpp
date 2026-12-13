#pragma once
#include "atmosphere/schema/InitialAtmosphere.hpp"
#include <optional>
#include <span>

namespace derivean::simulation::atmosphere {
// Report area-weighted partial pressures, never reconstruct individual
// molecular stocks from a global mean molar mass.
[[nodiscard]] bool summarizeColumns(InitialAtmosphere& gas, std::span<const double> areas, double gravity) noexcept;
[[nodiscard]] std::optional<GasAmounts> gasColumnMoles(const InitialAtmosphere& gas, std::span<const double> areas,
                                                       double gravity) noexcept;
} // namespace derivean::simulation::atmosphere
