#pragma once

#include <array>
#include <cmath>

namespace derivean::app {

// Deterministic static geological checkpoint cadence tuned so quitting or crashing during
// deep-time evolution loses at most ~20 s of compute across both rapid early-cooling and
// steady solid-lid eras (plus every stopped-early and landed committed age).
inline constexpr std::array<double, 9> kEarlyCheckpointAnchorsYears{
    10.0e6, 25.0e6, 50.0e6, 100.0e6, 150.0e6, 200.0e6, 300.0e6, 400.0e6, 500.0e6
};
inline constexpr double kMidEraStartYears = 500.0e6;
inline constexpr double kLateEraStartYears = 1000.0e6;
inline constexpr double kMidEraCheckpointStepYears = 50.0e6;
inline constexpr double kLateEraCheckpointStepYears = 100.0e6;
inline constexpr double kFinalCheckpointMarginYears = 1.0e6;

// Returns the next deterministic checkpoint anchor age (yr) strictly after `lastSavedAgeYears`.
[[nodiscard]] inline double nextCheckpointAgeYears(double lastSavedAgeYears) noexcept {
    const double saved = (std::isfinite(lastSavedAgeYears) && lastSavedAgeYears > 0.0) ? lastSavedAgeYears : 0.0;
    const double probe = saved + 1.0;
    for (double anchor : kEarlyCheckpointAnchorsYears) {
        if (anchor > probe) return anchor;
    }
    if (probe < kLateEraStartYears) {
        const double stepIdx = std::floor((probe - kMidEraStartYears) / kMidEraCheckpointStepYears) + 1.0;
        return kMidEraStartYears + stepIdx * kMidEraCheckpointStepYears;
    }
    const double stepIdx = std::floor((probe - kLateEraStartYears) / kLateEraCheckpointStepYears) + 1.0;
    return kLateEraStartYears + stepIdx * kLateEraCheckpointStepYears;
}

// Returns true when `stepAgeYears` has reached or passed the next scheduled checkpoint anchor
// while remaining far enough before `targetAgeYears` to avoid duplicating the final target save.
[[nodiscard]] inline bool shouldSaveCheckpointAt(double stepAgeYears, double lastSavedAgeYears,
                                                 double targetAgeYears) noexcept {
    if (!std::isfinite(stepAgeYears) || !std::isfinite(targetAgeYears) || stepAgeYears <= 0.0) return false;
    if (stepAgeYears + kFinalCheckpointMarginYears >= targetAgeYears) return false;
    return stepAgeYears >= nextCheckpointAgeYears(lastSavedAgeYears);
}

} // namespace derivean::app
