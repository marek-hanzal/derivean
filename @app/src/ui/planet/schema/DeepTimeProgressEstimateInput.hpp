#pragma once

#include <cstdint>

namespace derivean::application::ui {

struct DeepTimeProgressEstimateInput {
    std::uint64_t runIdentity = 0U;
    std::uint64_t seed = 0U;
    std::uint64_t stepCount = 0U;
    std::uint64_t currentStep = 0U;
    std::uint64_t targetStep = 0U;
    bool running = false;
    bool fastGenerationMode = true;
    bool visible = false;
};

} // namespace derivean::application::ui
