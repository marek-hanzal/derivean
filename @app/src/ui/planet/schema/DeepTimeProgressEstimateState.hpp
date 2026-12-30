#pragma once

#include <cstdint>

namespace derivean::application::ui {

struct DeepTimeProgressEstimateState {
    bool initialized = false;
    std::uint64_t runIdentity = 0U;
    std::uint64_t seed = 0U;
    std::uint64_t stepCount = 0U;
    std::uint64_t lastObservedStep = 0U;
    std::uint64_t lastObservedTargetStep = 0U;
    bool wasRunning = false;
    bool fastGenerationMode = true;
    bool hasLastStepTimestamp = false;
    double lastStepObservedAtSeconds = 0.0;
    bool hasSmoothedSecondsPerStep = false;
    double smoothedSecondsPerStep = 0.0;
    std::uint32_t completedWarmUpSamples = 0U;
    bool hasDisplayedRemainingEstimate = false;
    double displayedRemainingSeconds = 0.0;
    double lastDisplayUpdatedAtSeconds = 0.0;
};

} // namespace derivean::application::ui
