#pragma once

#include "cooling-schedule/fn/SampleCoolingSchedule.hpp"
#include "post-impact-cooling/schema/PostImpactRadialSession.hpp"
#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"

#include <cmath>
#include <optional>
#include <stop_token>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactRadialSession> buildPostImpactRadialSession(
    std::uint32_t samplesPerDoubling, double emissivity, MantleConvection convection,
    PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::ShallowReference);

[[nodiscard]] bool advancePostImpactRadialTrial(PostImpactRadialSession& session, const PostImpactRadialFrame& current,
                                                PostImpactRadialFrame& trial, double stepSeconds,
                                                double startAgeSeconds, double convectionDecisionStepSeconds);

template <typename ReadFrame>
[[nodiscard]] auto samplePostImpactRadialFrame(PostImpactRadialSession& session, double ageSeconds,
                                               ReadFrame&& readFrame, std::stop_token stop = {})
    -> std::optional<decltype(readFrame(session.confirmed, 0.0))> {
    if (!std::isfinite(ageSeconds) || ageSeconds < 0.0) {
        return std::nullopt;
    }
    return sampleCoolingSchedule(
        session.cursor, session.confirmed, session.trial, ageSeconds, session.setup.firstStepSeconds,
        session.setup.stepGrowth,
        [&](const auto& current, auto& trial, double step, double age, double lookahead, bool sampling) {
            return advancePostImpactRadialTrial(session, current, trial, step, age, sampling ? lookahead : step);
        },
        std::forward<ReadFrame>(readFrame), stop);
}

} // namespace derivean::simulation::postImpact
