#pragma once

#include "ui/planet/fn/DeepTimeProgressEstimator.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyDeepTimeProgressFormatting() {
    const auto checkText = [](const std::string& actual, const char* expected, const char* context) {
        if (actual != expected) {
            std::fprintf(stderr, "[deep-time-estimate-test] %s mismatch: got='%s' expected='%s'\n", context,
                         actual.c_str(), expected);
            return false;
        }
        return true;
    };

    bool passed = true;
    passed &= checkText(ui::formatDeepTimePercentageLabel(0U, 0U), "0.0%", "zero-target");
    passed &= checkText(ui::formatDeepTimePercentageLabel(0U, 4568U), "0.0%", "zero-step");
    passed &= checkText(ui::formatDeepTimePercentageLabel(425U, 1000U), "42.5%", "mid-percentage");
    passed &= checkText(ui::formatDeepTimePercentageLabel(29U, 100U), "29.0%", "exact-decimal-percentage");
    passed &= checkText(ui::formatDeepTimePercentageLabel(4567U, 4568U), "99.9%", "incomplete-cap-below-100");
    passed &= checkText(ui::formatDeepTimePercentageLabel(4568U, 4568U), "100%", "completed-exact");
    passed &= checkText(ui::formatDeepTimePercentageLabel(20U, 15U), "100%", "completed-above-target");

    passed &= checkText(ui::formatEstimatedRemainingDuration(0.0), "~0s", "zero-duration");
    passed &= checkText(ui::formatEstimatedRemainingDuration(0.3), "~1s", "sub-second-duration");
    passed &= checkText(ui::formatEstimatedRemainingDuration(-5.0), "~0s", "negative-duration");
    passed &= checkText(ui::formatEstimatedRemainingDuration(std::numeric_limits<double>::quiet_NaN()), "…", "nan");
    passed &= checkText(ui::formatEstimatedRemainingDuration(std::numeric_limits<double>::infinity()), "…", "inf");
    passed &= checkText(ui::formatEstimatedRemainingDuration(38.0), "~38s", "seconds-only");
    passed &= checkText(ui::formatEstimatedRemainingDuration(59.4), "~59s", "below-minute");
    passed &= checkText(ui::formatEstimatedRemainingDuration(59.6), "~1m 00s", "minute-rollover");
    passed &= checkText(ui::formatEstimatedRemainingDuration(258.0), "~4m 18s", "minutes-and-seconds");
    passed &= checkText(ui::formatEstimatedRemainingDuration(245.0), "~4m 05s", "zero-padded-seconds");
    passed &= checkText(ui::formatEstimatedRemainingDuration(3599.4), "~59m 59s", "below-hour");
    passed &= checkText(ui::formatEstimatedRemainingDuration(3599.6), "~1h 00m", "hour-rollover");
    passed &= checkText(ui::formatEstimatedRemainingDuration(4320.0), "~1h 12m", "hours-and-minutes");
    passed &= checkText(ui::formatEstimatedRemainingDuration(120.0 * 3600.0), "~120h", "hundred-hours-compact");
    passed &= checkText(ui::formatEstimatedRemainingDuration(5000.0 * 3600.0), "~>999h", "capped-hours");
    return passed;
}

[[nodiscard]] inline bool verifyDeepTimeWarmUpConvergenceAndThrottling() {
    ui::DeepTimeProgressEstimateState state{};
    ui::DeepTimeProgressEstimateInput input{
        .runIdentity = 1U,
        .seed = 42U,
        .stepCount = 4568U,
        .currentStep = 0U,
        .targetStep = 1000U,
        .running = true,
        .fastGenerationMode = true,
        .visible = true,
    };

    double clockSeconds = 10.0;
    auto display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    if (!display.visible || !display.warmingUp || display.hasRemainingEstimate || display.labelText != "0.0% · …") {
        std::fprintf(stderr, "[deep-time-estimate-test] Initial warm-up failed: '%s'\n", display.labelText.c_str());
        return false;
    }

    for (std::uint64_t step = 1U; step <= 3U; ++step) {
        clockSeconds += 0.5;
        input.currentStep = step;
        display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
        if (!display.warmingUp || display.hasRemainingEstimate || display.labelText.find("· …") == std::string::npos) {
            std::fprintf(stderr, "[deep-time-estimate-test] Expected warm-up at step %llu, got '%s'\n",
                         static_cast<unsigned long long>(step), display.labelText.c_str());
            return false;
        }
    }

    // 4th completed step interval exits warm-up immediately with exact 996 * 0.5 s = 498 s (~8m 18s).
    clockSeconds += 0.5;
    input.currentStep = 4U;
    display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    if (display.warmingUp || !display.hasRemainingEstimate || display.labelText != "0.4% · ~8m 18s" ||
        std::abs(state.smoothedSecondsPerStep - 0.5) > 1.0e-12) {
        std::fprintf(stderr, "[deep-time-estimate-test] Warm-up exit mismatch: '%s' smoothed=%.6f\n",
                     display.labelText.c_str(), state.smoothedSecondsPerStep);
        return false;
    }

    // Display throttling: rapid 0.2 s steps within 0.75 s hold displayed ETA while live percentage advances.
    clockSeconds += 0.2;
    input.currentStep = 5U;
    display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    if (display.labelText != "0.5% · ~8m 18s" || std::abs(display.displayedRemainingSeconds - 498.0) > 1.0e-9) {
        std::fprintf(stderr, "[deep-time-estimate-test] Display throttle did not hold estimate: '%s'\n",
                     display.labelText.c_str());
        return false;
    }

    // Once >= 0.75 s elapses, displayed remaining seconds refreshes cleanly.
    clockSeconds += 0.6;
    input.currentStep = 6U;
    display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    const double expectedSmoothedAfterStepFive = 0.5 + 0.10 * (0.2 - 0.5);
    const double expectedSmoothedAfterStepSix =
        expectedSmoothedAfterStepFive + 0.10 * (0.6 - expectedSmoothedAfterStepFive);
    if (std::abs(display.displayedRemainingSeconds - expectedSmoothedAfterStepSix * 994.0) > 1.0e-9) {
        std::fprintf(stderr, "[deep-time-estimate-test] Post-throttle refresh mismatch.\n");
        return false;
    }

    // Changing targetStep immediately recalculates remaining time using existing smoothedSecondsPerStep without reset.
    clockSeconds += 0.1;
    input.targetStep = 2000U;
    display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    if (display.warmingUp || !display.hasRemainingEstimate ||
        std::abs(display.displayedRemainingSeconds - expectedSmoothedAfterStepSix * 1994.0) > 1.0e-9) {
        std::fprintf(stderr, "[deep-time-estimate-test] Target change did not refresh estimate immediately.\n");
        return false;
    }

    // Era slowdown adaptation: step 7 includes the 0.1 s spent before the mid-step target change (2.1 s total),
    // proving mid-step target edits do not reset step timing, followed by 24 steps at 2.0 s/step.
    const double smoothedBeforeSlowdown = state.smoothedSecondsPerStep;
    for (int index = 0; index < 25; ++index) {
        clockSeconds += 2.0;
        ++input.currentStep;
        display = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    }
    const double expectedAfterStepSeven = smoothedBeforeSlowdown + 0.10 * (2.1 - smoothedBeforeSlowdown);
    const double expectedAfterSlowdown = 2.0 + (expectedAfterStepSeven - 2.0) * std::pow(0.9, 24.0);
    if (std::abs(state.smoothedSecondsPerStep - expectedAfterSlowdown) > 1.0e-9 || !display.hasRemainingEstimate) {
        std::fprintf(stderr, "[deep-time-estimate-test] Era slowdown mismatch: got=%.9f expected=%.9f\n",
                     state.smoothedSecondsPerStep, expectedAfterSlowdown);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyDeepTimePauseOutliersAndResets() {
    ui::DeepTimeProgressEstimateState state{};
    ui::DeepTimeProgressEstimateInput input{
        .runIdentity = 1U,
        .seed = 7U,
        .stepCount = 1000U,
        .currentStep = 100U,
        .targetStep = 1000U,
        .running = true,
        .fastGenerationMode = true,
        .visible = true,
    };
    double clockSeconds = 100.0;
    const auto advanceUniformSteps = [&](int count, double secondsPerStep) {
        ui::DeepTimeProgressEstimateDisplay latest{};
        for (int index = 0; index < count; ++index) {
            clockSeconds += secondsPerStep;
            ++input.currentStep;
            latest = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
        }
        return latest;
    };

    static_cast<void>(ui::updateDeepTimeProgressEstimate(state, input, clockSeconds));
    static_cast<void>(advanceUniformSteps(4, 1.0));
    if (std::abs(state.smoothedSecondsPerStep - 1.0) > 1.0e-12) {
        return false;
    }

    // Pause hides estimate cleanly, and a 1000 s pause never contaminates post-resume step speed.
    input.running = false;
    const auto pausedDisplay = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds + 0.2);
    if (!pausedDisplay.visible || pausedDisplay.hasRemainingEstimate || pausedDisplay.warmingUp ||
        pausedDisplay.labelText != "10.4%") {
        return false;
    }
    clockSeconds += 1000.0;
    input.running = true;
    const auto resumedStart = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    const auto resumedSettled = advanceUniformSteps(4, 1.0);
    if (!resumedStart.warmingUp || resumedStart.labelText != "10.4% · …" || resumedSettled.warmingUp ||
        !resumedSettled.hasRemainingEstimate || std::abs(state.smoothedSecondsPerStep - 1.0) > 1.0e-12) {
        return false;
    }

    // OS-sleep gap (> 120 s) is ignored completely; 90 s stall (<= 120 s) is clamped to 60 s ceiling.
    static_cast<void>(advanceUniformSteps(1, 300.0));
    if (std::abs(state.smoothedSecondsPerStep - 1.0) > 1.0e-12) {
        return false;
    }
    static_cast<void>(advanceUniformSteps(1, 90.0));
    if (std::abs(state.smoothedSecondsPerStep - (1.0 + 0.10 * (60.0 - 1.0))) > 1.0e-9) {
        return false;
    }

    // Fast mode toggle resets warm-up and adapts cleanly to live preview speed (3.0 s/step).
    input.fastGenerationMode = false;
    clockSeconds += 1.0;
    const auto toggledStart = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds);
    const auto toggledSettled = advanceUniformSteps(4, 3.0);
    if (!toggledStart.warmingUp || toggledSettled.warmingUp || std::abs(state.smoothedSecondsPerStep - 3.0) > 1.0e-12) {
        return false;
    }

    // Multi-step batch averages per-step duration cleanly, and NaN timestamps never corrupt state.
    clockSeconds += 1.0;
    input.currentStep += 5U;
    static_cast<void>(ui::updateDeepTimeProgressEstimate(state, input, clockSeconds));
    const double expectedAfterBatch = 3.0 + (1.0 - std::pow(0.9, 5.0)) * (0.2 - 3.0);
    const auto nanClockDisplay =
        ui::updateDeepTimeProgressEstimate(state, input, std::numeric_limits<double>::quiet_NaN());
    if (std::abs(state.smoothedSecondsPerStep - expectedAfterBatch) > 1.0e-9 ||
        !std::isfinite(nanClockDisplay.displayedRemainingSeconds) || nanClockDisplay.displayedRemainingSeconds < 0.0) {
        return false;
    }

    // Step rewind resets state, completion displays "100%", hidden modes clear cleanly, and new runs reset state.
    input.currentStep = 10U;
    const auto rewoundDisplay = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds + 1.0);
    input.currentStep = input.targetStep;
    input.running = false;
    const auto completedDisplay = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds + 2.0);
    input.visible = false;
    const auto hiddenDisplay = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds + 50.0);
    input.visible = true;
    input.runIdentity = 2U;
    input.seed = 99U;
    input.currentStep = 0U;
    input.running = true;
    const auto newRunDisplay = ui::updateDeepTimeProgressEstimate(state, input, clockSeconds + 51.0);
    return rewoundDisplay.warmingUp && completedDisplay.completed && completedDisplay.labelText == "100%" &&
           !completedDisplay.hasRemainingEstimate && !hiddenDisplay.visible && hiddenDisplay.labelText.empty() &&
           newRunDisplay.warmingUp && newRunDisplay.labelText == "0.0% · …" && !state.hasSmoothedSecondsPerStep;
}

[[nodiscard]] inline bool verifyDeepTimeProgressEstimatorContracts() {
    return verifyDeepTimeProgressFormatting() && verifyDeepTimeWarmUpConvergenceAndThrottling() &&
           verifyDeepTimePauseOutliersAndResets();
}

} // namespace derivean::application::test
