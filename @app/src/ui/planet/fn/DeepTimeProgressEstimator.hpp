#pragma once

#include "ui/planet/schema/DeepTimeProgressEstimateDisplay.hpp"
#include "ui/planet/schema/DeepTimeProgressEstimateInput.hpp"
#include "ui/planet/schema/DeepTimeProgressEstimateState.hpp"

#include <cstdint>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] double computeDeepTimeCompletionFraction(std::uint64_t currentStep, std::uint64_t targetStep) noexcept;
[[nodiscard]] std::string formatDeepTimePercentageLabel(std::uint64_t currentStep, std::uint64_t targetStep);
[[nodiscard]] std::string formatEstimatedRemainingDuration(double remainingSeconds);
[[nodiscard]] DeepTimeProgressEstimateDisplay updateDeepTimeProgressEstimate(DeepTimeProgressEstimateState& state,
                                                                             const DeepTimeProgressEstimateInput& input,
                                                                             double monotonicNowSeconds);

} // namespace derivean::application::ui
