#pragma once
#include "work-queue/service/WorkQueue.hpp"
#include <mutex>

namespace derivean::engine::test {
// Drive the same batch API with both adversarial orders, in addition to unrestricted worker races.
// Only the ordered controls serialize evaluation. Workers can claim queue slots in any order.
enum class CompletionOrder { unrestricted, forward, reverse };

struct OrderedBatches {
    WorkQueue& workers;
    CompletionOrder order;
    std::size_t largestBatch = 0;

    template <typename Evaluate> void runBatch(std::size_t count, Evaluate&& evaluate) {
        largestBatch = std::max(largestBatch, count);
        if (order == CompletionOrder::unrestricted || count < 2) {
            workers.runBatch(count, evaluate);
            return;
        }
        std::mutex ordering;
        std::size_t next = 0;
        workers.runBatch(count, [&](std::size_t) {
            const std::lock_guard lock{ordering};
            const auto index = next++;
            evaluate(order == CompletionOrder::reverse ? count - 1 - index : index);
        });
    }
};
} // namespace derivean::engine::test
