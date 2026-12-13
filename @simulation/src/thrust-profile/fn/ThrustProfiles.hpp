#pragma once

#include "thrust-profile/schema/ThrustProfile.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::planet {

struct PlanetMaterials;

// Current entries from either side of the contact, heaviest first. An empty
// result is a resolved column without an entry. Invalid readings have no value.
[[nodiscard]] std::optional<std::vector<ThrustProfile>> thrustProfiles(const PlanetMaterials& materials,
                                                                       std::uint32_t cellIndex);

} // namespace derivean::simulation::planet
