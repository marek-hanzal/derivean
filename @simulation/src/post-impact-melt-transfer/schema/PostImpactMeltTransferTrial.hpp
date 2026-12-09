#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransfer.hpp"
#include "post-impact-melt-transfer/schema/PostImpactMeltTransferGeometry.hpp"

namespace derivean::simulation::postImpact {

inline constexpr double postImpactMeltTrialRelativeHeadDifference = 0.01;

struct PostImpactMeltTransferTrial {
    PostImpactMeltTransferGeometry geometry;
    PostImpactMeltTransfer accepted{};
    bool raised = false;
};

} // namespace derivean::simulation::postImpact
