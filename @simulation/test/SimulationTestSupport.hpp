#pragma once

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <source_location>

namespace derivean::simulation::test {

// Workers reuse threads. Reset the context for each scheduled suite before running any checks.
struct SimulationTestContext {
    const char* executable = "";
    const char* suiteName = "";
    const char* groupArguments = "";
    bool verbose = false;
    std::size_t checks = 0;
};

inline thread_local SimulationTestContext currentTest{};

inline void reportSimulationFailure(const char* description, const std::source_location& location) noexcept {
    std::fprintf(stderr, "[FAIL] %s (%s:%u) %s\n  Rerun \"%s\" %s--only %s --verbose\n", currentTest.suiteName,
                 location.file_name(), static_cast<unsigned>(location.line()), description, currentTest.executable,
                 currentTest.groupArguments, currentTest.suiteName);
    std::fflush(stderr);
}

inline void requireSimulationCondition(int& failureCount, bool condition, const char* description,
                                       std::source_location location = std::source_location::current()) noexcept {
    ++currentTest.checks;
    if (!condition) {
        ++failureCount;
        reportSimulationFailure(description, location);
    } else if (currentTest.verbose) {
        std::printf("[PASS] %s\n", description);
    }
}

inline void requireSimulationNear(int& failureCount, const char* inputs, double actual, double expected,
                                  double absoluteTolerance, const char* unit,
                                  std::source_location location = std::source_location::current()) noexcept {
    const bool passed = std::abs(actual - expected) < absoluteTolerance;
    if (passed && !currentTest.verbose) {
        ++currentTest.checks;
        return;
    }
    char details[512];
    std::snprintf(details, sizeof(details), "%s | expected %.17g %s, actual %.17g %s, absolute error < %.6g %s", inputs,
                  expected, unit, actual, unit, absoluteTolerance, unit);
    requireSimulationCondition(failureCount, passed, details, location);
}

} // namespace derivean::simulation::test
