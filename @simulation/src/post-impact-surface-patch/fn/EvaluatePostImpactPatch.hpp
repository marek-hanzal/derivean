#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchReadings.hpp"

namespace derivean::simulation::postImpact {

// The strip and two-layer fracture fixtures run in Center conduction mode.
[[nodiscard]] std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(
    double elapsedSeconds, MantleConvection centerConvection,
    std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling, std::optional<LidBondGeometry> bondGeometry = std::nullopt);

} // namespace derivean::simulation::postImpact
