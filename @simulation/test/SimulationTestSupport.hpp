#pragma once

#include <cstdio>

namespace derivean::simulation::test {

inline void requireSimulationCondition(int& failureCount, bool condition, const char* description) noexcept {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

} // namespace derivean::simulation::test
