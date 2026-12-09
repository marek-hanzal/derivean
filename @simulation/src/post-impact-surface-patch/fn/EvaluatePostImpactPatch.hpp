#pragma once

#include "parallel-execution/schema/ParallelExecutor.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchSession.hpp"

#include <optional>
#include <stop_token>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPatchSession> buildPostImpactPatchSession(
    MantleConvection centerConvection, std::uint32_t samplesPerDoubling, std::optional<LidBondGeometry> bondGeometry,
    PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::ShallowReference);

[[nodiscard]] std::optional<PostImpactPatchReadings> samplePostImpactPatch(
    PostImpactPatchSession& session, double elapsedSeconds, std::stop_token stop = {}, ParallelExecutor executor = {});

// The strip and two-layer fracture fixtures run in Center conduction mode.
[[nodiscard]] std::optional<PostImpactPatchReadings> evaluatePostImpactPatch(
    double elapsedSeconds, MantleConvection centerConvection,
    std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling, std::optional<LidBondGeometry> bondGeometry = std::nullopt);

} // namespace derivean::simulation::postImpact
