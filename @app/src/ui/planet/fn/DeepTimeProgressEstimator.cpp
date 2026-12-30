#include "ui/planet/fn/DeepTimeProgressEstimator.hpp"

#include "ui/planet/constant/DeepTimeProgressEstimateConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>

namespace derivean::application::ui {
namespace {

void clearDisplayedEstimate(DeepTimeProgressEstimateState& state) noexcept {
    state.hasDisplayedRemainingEstimate = false;
    state.displayedRemainingSeconds = 0.0;
}

void resetMovingAverageAndWarmUp(DeepTimeProgressEstimateState& state, std::uint64_t currentStep, bool running,
                                 bool timestampValid, double monotonicNowSeconds) noexcept {
    state.lastObservedStep = currentStep;
    state.hasLastStepTimestamp = running && timestampValid;
    state.lastStepObservedAtSeconds = state.hasLastStepTimestamp ? monotonicNowSeconds : 0.0;
    state.hasSmoothedSecondsPerStep = false;
    state.smoothedSecondsPerStep = 0.0;
    state.completedWarmUpSamples = 0U;
    clearDisplayedEstimate(state);
    state.lastDisplayUpdatedAtSeconds = 0.0;
}

void recordCompletedStepInterval(DeepTimeProgressEstimateState& state, std::uint64_t deltaSteps,
                                 double elapsedSeconds) noexcept {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds <= 0.0 ||
        elapsedSeconds > deepTimeEstimateSleepGapIgnoreThresholdSeconds || deltaSteps == 0U) {
        return;
    }

    const double rawSecondsPerStep = elapsedSeconds / static_cast<double>(deltaSteps);
    const double referenceSecondsPerStep = state.hasSmoothedSecondsPerStep ? state.smoothedSecondsPerStep : 0.0;
    const double outlierCeilingSeconds = std::max(referenceSecondsPerStep * deepTimeEstimateOutlierCeilingMultiplier,
                                                  deepTimeEstimateMinimumOutlierCeilingSeconds);
    const double clampedSecondsPerStep = std::clamp(rawSecondsPerStep, 0.0, outlierCeilingSeconds);

    if (!state.hasSmoothedSecondsPerStep) {
        state.smoothedSecondsPerStep = clampedSecondsPerStep;
        state.hasSmoothedSecondsPerStep = true;
    } else {
        const std::uint64_t batchSteps = std::min(deltaSteps, deepTimeEstimateMaximumBatchSteps);
        const double effectiveAlpha = batchSteps == 1U
                                          ? deepTimeEstimateExponentialMovingAverageAlpha
                                          : (1.0 - std::pow(1.0 - deepTimeEstimateExponentialMovingAverageAlpha,
                                                            static_cast<double>(batchSteps)));
        state.smoothedSecondsPerStep += effectiveAlpha * (clampedSecondsPerStep - state.smoothedSecondsPerStep);
    }

    if (state.completedWarmUpSamples < deepTimeEstimateWarmUpSampleThreshold) {
        ++state.completedWarmUpSamples;
    }
}

} // namespace

double computeDeepTimeCompletionFraction(std::uint64_t currentStep, std::uint64_t targetStep) noexcept {
    const std::uint64_t denominator = std::max<std::uint64_t>(targetStep, 1U);
    const double rawFraction = static_cast<double>(currentStep) / static_cast<double>(denominator);
    return std::isfinite(rawFraction) ? std::clamp(rawFraction, 0.0, 1.0) : 0.0;
}

std::string formatDeepTimePercentageLabel(std::uint64_t currentStep, std::uint64_t targetStep) {
    if (targetStep > 0U && currentStep >= targetStep) {
        return "100%";
    }
    const double completionFraction = computeDeepTimeCompletionFraction(currentStep, targetStep);
    const double roundedTenths = std::round(completionFraction * 1000.0);
    const auto tenthsPercent = static_cast<std::uint32_t>(std::clamp(roundedTenths, 0.0, 999.0));
    return std::format("{}.{}%", tenthsPercent / 10U, tenthsPercent % 10U);
}

std::string formatEstimatedRemainingDuration(double remainingSeconds) {
    if (!std::isfinite(remainingSeconds)) {
        return "…";
    }
    if (remainingSeconds <= 0.0) {
        return "~0s";
    }
    constexpr double maximumDisplayableHoursSeconds = 1000.0 * 3600.0;
    if (remainingSeconds >= maximumDisplayableHoursSeconds) {
        return "~>999h";
    }

    std::uint64_t totalWholeSeconds = static_cast<std::uint64_t>(std::llround(remainingSeconds));
    if (totalWholeSeconds == 0U) {
        totalWholeSeconds = 1U;
    }
    if (totalWholeSeconds < 60U) {
        return std::format("~{}s", totalWholeSeconds);
    }
    if (totalWholeSeconds < 3600U) {
        const std::uint64_t minutes = totalWholeSeconds / 60U;
        const std::uint64_t seconds = totalWholeSeconds % 60U;
        return std::format("~{}m {:02}s", minutes, seconds);
    }

    const std::uint64_t totalWholeMinutes = (totalWholeSeconds + 30U) / 60U;
    const std::uint64_t hours = totalWholeMinutes / 60U;
    const std::uint64_t minutes = totalWholeMinutes % 60U;
    if (hours >= 1000U) {
        return "~>999h";
    }
    if (hours >= 100U) {
        return std::format("~{}h", hours);
    }
    return std::format("~{}h {:02}m", hours, minutes);
}

DeepTimeProgressEstimateDisplay updateDeepTimeProgressEstimate(DeepTimeProgressEstimateState& state,
                                                               const DeepTimeProgressEstimateInput& input,
                                                               double monotonicNowSeconds) {
    const bool timestampValid = std::isfinite(monotonicNowSeconds);
    const bool runIdentityChanged = !state.initialized || input.runIdentity != state.runIdentity ||
                                    input.seed != state.seed || input.stepCount != state.stepCount ||
                                    input.currentStep < state.lastObservedStep;
    const bool targetStepChanged = state.initialized && input.targetStep != state.lastObservedTargetStep;

    if (runIdentityChanged) {
        state = DeepTimeProgressEstimateState{};
        state.initialized = true;
        state.runIdentity = input.runIdentity;
        state.seed = input.seed;
        state.stepCount = input.stepCount;
        state.lastObservedTargetStep = input.targetStep;
        state.fastGenerationMode = input.fastGenerationMode;
        resetMovingAverageAndWarmUp(state, input.currentStep, input.visible && input.running, timestampValid,
                                    monotonicNowSeconds);
    }

    if (!input.visible) {
        state.wasRunning = false;
        state.hasLastStepTimestamp = false;
        clearDisplayedEstimate(state);
        state.lastObservedStep = input.currentStep;
        state.lastObservedTargetStep = input.targetStep;
        state.fastGenerationMode = input.fastGenerationMode;
        return DeepTimeProgressEstimateDisplay{};
    }

    if (!runIdentityChanged) {
        if (input.fastGenerationMode != state.fastGenerationMode) {
            state.fastGenerationMode = input.fastGenerationMode;
            resetMovingAverageAndWarmUp(state, input.currentStep, input.running, timestampValid, monotonicNowSeconds);
        } else if (input.running && !state.wasRunning) {
            resetMovingAverageAndWarmUp(state, input.currentStep, true, timestampValid, monotonicNowSeconds);
        } else if (!input.running) {
            state.hasLastStepTimestamp = false;
            clearDisplayedEstimate(state);
            state.lastObservedStep = input.currentStep;
        } else if (input.currentStep > state.lastObservedStep) {
            const std::uint64_t deltaSteps = input.currentStep - state.lastObservedStep;
            if (state.hasLastStepTimestamp && timestampValid) {
                recordCompletedStepInterval(state, deltaSteps, monotonicNowSeconds - state.lastStepObservedAtSeconds);
            }
            state.lastObservedStep = input.currentStep;
            if (timestampValid) {
                state.hasLastStepTimestamp = true;
                state.lastStepObservedAtSeconds = monotonicNowSeconds;
            }
        } else if (!state.hasLastStepTimestamp && timestampValid) {
            state.hasLastStepTimestamp = true;
            state.lastStepObservedAtSeconds = monotonicNowSeconds;
        }
    }

    state.lastObservedTargetStep = input.targetStep;
    state.wasRunning = input.running;

    const bool completed = input.targetStep > 0U && input.currentStep >= input.targetStep;
    const double completionPercentage = 100.0 * computeDeepTimeCompletionFraction(input.currentStep, input.targetStep);
    const std::string percentageText = formatDeepTimePercentageLabel(input.currentStep, input.targetStep);

    if (completed || !input.running) {
        clearDisplayedEstimate(state);
        return DeepTimeProgressEstimateDisplay{
            .visible = true,
            .completed = completed,
            .completionPercentage = completed ? 100.0 : completionPercentage,
            .labelText = completed ? std::string{"100%"} : percentageText,
        };
    }

    const bool readyForEstimate = state.hasSmoothedSecondsPerStep &&
                                  state.completedWarmUpSamples >= deepTimeEstimateWarmUpSampleThreshold &&
                                  std::isfinite(state.smoothedSecondsPerStep) && state.smoothedSecondsPerStep >= 0.0;
    if (!readyForEstimate) {
        clearDisplayedEstimate(state);
        return DeepTimeProgressEstimateDisplay{
            .visible = true,
            .warmingUp = true,
            .completionPercentage = completionPercentage,
            .labelText = std::format("{} · …", percentageText),
        };
    }

    const std::uint64_t remainingSteps =
        input.targetStep > input.currentStep ? (input.targetStep - input.currentStep) : 0U;
    const double rawRemainingSeconds = state.smoothedSecondsPerStep * static_cast<double>(remainingSteps);
    const double safeRemainingSeconds =
        (std::isfinite(rawRemainingSeconds) && rawRemainingSeconds > 0.0) ? rawRemainingSeconds : 0.0;
    const bool throttleElapsed =
        !state.hasDisplayedRemainingEstimate || !timestampValid ||
        (monotonicNowSeconds - state.lastDisplayUpdatedAtSeconds) >= deepTimeEstimateDisplayThrottleIntervalSeconds ||
        monotonicNowSeconds < state.lastDisplayUpdatedAtSeconds;
    if (targetStepChanged || throttleElapsed) {
        state.displayedRemainingSeconds = safeRemainingSeconds;
        state.hasDisplayedRemainingEstimate = true;
        if (timestampValid) {
            state.lastDisplayUpdatedAtSeconds = monotonicNowSeconds;
        }
    }

    return DeepTimeProgressEstimateDisplay{
        .visible = true,
        .hasRemainingEstimate = true,
        .completionPercentage = completionPercentage,
        .displayedRemainingSeconds = state.displayedRemainingSeconds,
        .labelText =
            std::format("{} · {}", percentageText, formatEstimatedRemainingDuration(state.displayedRemainingSeconds)),
    };
}

} // namespace derivean::application::ui
