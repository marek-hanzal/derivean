#pragma once
#include "iron/schema/Branch.hpp"
#include "iron/schema/MolarState.hpp"
#include <optional>

namespace derivean::simulation::iron {
[[nodiscard]] std::optional<MolarState> molarState(const Branch& branch, double pressurePascals,
                                                   double temperatureKelvin);
} // namespace derivean::simulation::iron
