#pragma once
#include "work-queue/service/WorkQueue.hpp"
#include <stop_token>

namespace derivean::engine::planetRun {
struct InitializationQueue {
    WorkQueue& workers;
    std::stop_token cancellation;

    // Abandon an obsolete radial pass or material batch without releasing any of its partial results.
    void runBatch(std::size_t count, auto&& evaluate) const {
        workers.runBatch(count, [&](std::size_t index) {
            if (cancellation.stop_requested()) {
                throw std::runtime_error("Planet initialization cancelled");
            }
            evaluate(index);
        });
    }
};
} // namespace derivean::engine::planetRun
