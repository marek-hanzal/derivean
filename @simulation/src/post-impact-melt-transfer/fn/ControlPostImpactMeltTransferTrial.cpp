#include "post-impact-melt-transfer/fn/ControlPostImpactMeltTransferTrial.hpp"

#include "post-impact-melt-transfer/fn/SamplePostImpactMeltTransfer.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {
namespace {

bool acceptTrial(PostImpactMeltTransferTrial& trial, bool raised, double elapsedSeconds) noexcept {
    // Both starts contain the same liquid. Move one percent of the depth as head difference in the raised control.
    const double headDifference = raised ? postImpactMeltTrialRelativeHeadDifference * trial.geometry.referenceDepthMeters : 0.0;
    const auto sample = samplePostImpactMeltTransfer(trial.geometry, headDifference, elapsedSeconds);
    if (!sample) return false;
    trial.accepted = *sample;
    trial.raised = raised;
    return true;
}

} // namespace

bool resetPostImpactMeltTransferTrial(PostImpactMeltTransferTrial& trial, bool raised) noexcept {
    return acceptTrial(trial, raised, 0.0);
}

bool advancePostImpactMeltTransferTrial(PostImpactMeltTransferTrial& trial, double seconds) noexcept {
    if (!std::isfinite(seconds) || seconds <= 0.0) return false;
    const double next = std::min(trial.accepted.elapsedSeconds + seconds, trial.accepted.periodSeconds);
    return next > trial.accepted.elapsedSeconds && acceptTrial(trial, trial.raised, next);
}

} // namespace derivean::simulation::postImpact
