#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchReadings.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(
    double elapsedSeconds, MantleConvection centerConvection,
    std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling);

} // namespace derivean::simulation::postImpact
