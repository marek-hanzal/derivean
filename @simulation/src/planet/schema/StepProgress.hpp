#pragma once

#include <atomic>

namespace derivean::simulation::planet {

// The private worker publishes only progress. Cancellation discards its candidate.
struct StepProgress {
    std::atomic<double> fraction{0.0};
    std::atomic<bool> cancelled{false};
};

} // namespace derivean::simulation::planet
