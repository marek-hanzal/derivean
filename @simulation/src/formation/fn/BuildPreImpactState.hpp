#pragma once

#include "formation/schema/PreImpactState.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::formation {

// Called once per new planet, before the inventory is partitioned or the grid exists.
[[nodiscard]] std::optional<PreImpactState> buildPreImpactState(std::uint64_t seed,
                                                                double planetMassKilograms) noexcept;

} // namespace derivean::simulation::formation
