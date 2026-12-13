#pragma once

namespace derivean::engine::test {
// Observations of accepted intervals only. This log is outside the physical continuation.
struct EventBoundary {
    double seconds;
    double lowerJoules;
    double upperJoules;
    double sentJoules;
    double returnedJoules;
    double pendingJoules;
};
} // namespace derivean::engine::test
