#pragma once
#include "work-queue/service/WorkQueue.hpp"
#include <stop_token>

namespace derivean::engine::planetRun {
struct PlanetQueue {
    core::WorkQueue& workers;
    std::stop_token cancellation;

    // Abandon an obsolete physical batch without releasing any of its partial results.
    // Single-task batches execute directly so inner node passes may safely use the WorkQueue without nesting.
    void runBatch(std::size_t count, auto&& evaluate) const {
        if (count <= 1U) {
            for (std::size_t index = 0U; index < count; ++index) {
                if (cancellation.stop_requested()) {
                    throw std::runtime_error("Planet calculation cancelled");
                }
                evaluate(index);
            }
            return;
        }
        workers.runBatch(count, [&](std::size_t index) {
            if (cancellation.stop_requested()) {
                throw std::runtime_error("Planet calculation cancelled");
            }
            evaluate(index);
        });
    }
};
} // namespace derivean::engine::planetRun
