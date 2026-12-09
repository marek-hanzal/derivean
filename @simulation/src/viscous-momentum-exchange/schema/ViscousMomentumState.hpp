#pragma once

namespace derivean::simulation::viscousMomentumExchange {

struct ViscousMomentumState {
    double firstMomentumKilogramMetersPerSecond;
    double secondMomentumKilogramMetersPerSecond;
    double accumulatedHeatJoules;
};

} // namespace derivean::simulation::viscousMomentumExchange
