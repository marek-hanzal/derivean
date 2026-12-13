#pragma once

#include "lava-cooling/schema/LavaContact.hpp"
#include "lava-cooling/schema/LavaCooling.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Cumulative excess over S05 from first contact, before the two thermal layers meet.
// Supply the separated liquid energy including fusion, and solid ground at 0 Pa.
// At zero seconds the contact temperature is its right limit. The caller limits
// both fronts and losses together to the available mass and energy.
[[nodiscard]] std::optional<LavaCooling> coolLava(const LavaContact& contact, double seconds) noexcept;

} // namespace derivean::simulation::planet
