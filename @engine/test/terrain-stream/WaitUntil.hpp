#pragma once
#include "calculation-acceptance/Expect.hpp"
#include <chrono>
#include <thread>

namespace derivean::engine::test {
inline void waitUntil(std::string_view message, auto condition,
                      std::chrono::milliseconds timeout = std::chrono::seconds(30)) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    while (!condition()) {
        require(std::chrono::steady_clock::now() < deadline, message);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
}
} // namespace derivean::engine::test
