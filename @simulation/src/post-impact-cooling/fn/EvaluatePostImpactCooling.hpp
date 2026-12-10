#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingState.hpp"
#include "post-impact-cooling/schema/PostImpactRadialSession.hpp"
#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"

#include <optional>
#include <stop_token>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactCoolingState> samplePostImpactCooling(PostImpactRadialSession& session,
                                                                            double elapsedSeconds,
                                                                            std::stop_token stop = {});

[[nodiscard]] std::optional<PostImpactCoolingState> evaluatePostImpactCooling(
    double elapsedSeconds, std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling,
    double emissivity = bareSurfaceEmissivity, MantleConvection convection = MantleConvection::Enabled,
    PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::ShallowReference);

} // namespace derivean::simulation::postImpact
