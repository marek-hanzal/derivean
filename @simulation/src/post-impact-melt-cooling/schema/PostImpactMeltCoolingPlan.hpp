#pragma once

namespace derivean::simulation::postImpact {

struct PostImpactMeltCoolingPlan {
    double startAgeSeconds;
    double preparedFirstCellMassFraction;

    bool operator==(const PostImpactMeltCoolingPlan&) const = default;
};

} // namespace derivean::simulation::postImpact
