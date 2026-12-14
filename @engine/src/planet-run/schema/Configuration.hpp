#pragma once
#include <cstdint>

namespace derivean::engine::planetRun {
struct Configuration {
    std::uint64_t seed = 42;
    unsigned surfaceRefinements = 1;
    std::uint64_t stepCount = 8;
    std::uint64_t targetStep = 0;

    bool operator==(const Configuration&) const = default;
};
} // namespace derivean::engine::planetRun
