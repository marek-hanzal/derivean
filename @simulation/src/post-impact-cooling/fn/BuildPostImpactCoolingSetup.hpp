#pragma once

#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactCoolingSetup> buildPostImpactCoolingSetup(std::uint32_t samplesPerDoubling);

} // namespace derivean::simulation::postImpact
