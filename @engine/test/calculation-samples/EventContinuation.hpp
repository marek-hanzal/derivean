#pragma once
#include "sample-time/schema/ExactSeconds.hpp"

namespace derivean::engine::test {
// Complete input for resuming the #467 control. No iteration values, attempt counters or diagnostic history.
struct EventContinuation {
    simulation::time::ExactSeconds originSeconds;
    double pulseJoules = 20;
    double receivedJoules = 0;
    double pendingJoules = 0;

    double independentIntegralJoules = 0;
    double alertJoules = 0;

    bool operator==(const EventContinuation&) const = default;
};
} // namespace derivean::engine::test
