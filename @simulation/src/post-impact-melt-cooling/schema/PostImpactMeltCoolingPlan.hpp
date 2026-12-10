#pragma once

#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactMeltCoolingPlan {
    time::SimulationClock startClock;
    double preparedFirstCellMassFraction;

    [[nodiscard]] bool operator==(const PostImpactMeltCoolingPlan& other) const noexcept {
        return preparedFirstCellMassFraction == other.preparedFirstCellMassFraction &&
               time::areSimulationClocksEqual(startClock, other.startClock);
    }
};

} // namespace derivean::simulation::postImpact
