#pragma once

#include "relief-profile/schema/ReliefProfile.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::planet {

struct PlanetMaterials;

[[nodiscard]] std::optional<ReliefProfile> reliefProfile(const PlanetMaterials& materials, std::uint32_t cell);

} // namespace derivean::simulation::planet
