#pragma once
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::test {
// Drive the same batch API with both adversarial orders, in addition to unrestricted worker races.
// Admission in monotone ticket order avoids waiting for an index the queue hasn't assigned yet.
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
        std::atomic<std::size_t> next{0};
        workers.runBatch(count, [&](std::size_t ticket) {
            auto current = next.load();
            while (current != ticket && current != count) {
                next.wait(current);
                current = next.load();
            }
            if (current == count) {
                return;
            }
            try {
                evaluate(order == CompletionOrder::reverse ? count - 1 - ticket : ticket);
            } catch (...) {
                next.store(count);
                next.notify_all();
                throw;
            }
            next.store(ticket + 1);
            next.notify_all();
        });
    }
};
} // namespace derivean::engine::test
