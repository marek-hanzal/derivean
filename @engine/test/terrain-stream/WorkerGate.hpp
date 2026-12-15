#pragma once
#include "calculation-acceptance/Expect.hpp"
#include <future>

namespace derivean::engine::test {
struct WorkerGate {
    std::promise<void> entered;
    std::future<void> started = entered.get_future();
    std::future<void> released;

    // Take the promise after constructing the worker, before requesting work. Unwinding breaks
    // the promise and wakes wait_for before the worker joins, even if an assertion fails.
    [[nodiscard]] std::promise<void> releaseOnExit() {
        std::promise<void> release;
        released = release.get_future();
        return release;
    }

    void hold() {
        entered.set_value();
        require(released.wait_for(std::chrono::seconds(10)) == std::future_status::ready, "worker release timed out");
    }
};
} // namespace derivean::engine::test
