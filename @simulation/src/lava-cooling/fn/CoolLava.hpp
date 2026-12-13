#pragma once

#include "lava-cooling/schema/LavaContact.hpp"
#include "lava-cooling/schema/LavaCooling.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<LavaCooling> coolLava(const LavaContact& contact, double seconds) noexcept;

} // namespace derivean::simulation::planet
