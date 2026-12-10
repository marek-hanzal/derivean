#pragma once

#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"
#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactCoolingSetup> buildPostImpactCoolingSetup(
    std::uint32_t samplesPerDoubling, PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::ShallowReference);

} // namespace derivean::simulation::postImpact
