#pragma once
#include <cstdint>

namespace derivean::engine::execution {
// Per feedback loop and per sample respectively. Work supplied to executeSample only limits this call.
struct ExecutionLimits {
    std::uint64_t maximumIterations = 32;
    std::uint64_t maximumSubdivisions = 4096;
};
} // namespace derivean::engine::execution
