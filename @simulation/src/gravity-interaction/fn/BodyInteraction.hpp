#pragma once
#include "gravity-interaction/schema/GravityBody.hpp"
#include "gravity-interaction/schema/GravityInteraction.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::gravity {
[[nodiscard]] std::expected<GravityInteraction, std::string> bodyInteraction(const GravityBody& first,
                                                                             const GravityBody& second,
                                                                             const world::MaterialVolume& firstExtent,
                                                                             const world::MaterialVolume& secondExtent);
} // namespace derivean::simulation::gravity
