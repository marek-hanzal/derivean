#pragma once

#include "post-impact-column-pair/schema/PostImpactColumnPairReadings.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactColumnPairReadings> evaluatePostImpactColumnPair(
    double elapsedSeconds, MantleConvection eastConvection,
    std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling);

} // namespace derivean::simulation::postImpact
