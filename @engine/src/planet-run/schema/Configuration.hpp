#pragma once
#include "initial-mixing-regions/schema/Settings.hpp"
#include <cstdint>

namespace derivean::engine::planetRun {
struct Configuration {
    std::uint64_t seed = 42;
    unsigned surfaceRefinements = 1;
    // Deep Time spans 4 568 000 000 Julian years. Each default interval covers 1 000 000 Julian years.
    std::uint64_t stepCount = 4568;
    std::uint64_t targetStep = 0;
    double mixingAmplitude = simulation::initialMixing::Settings{}.amplitude;

    bool operator==(const Configuration&) const = default;
};
} // namespace derivean::engine::planetRun
