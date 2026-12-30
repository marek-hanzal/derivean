#pragma once

#include <cstdint>

namespace derivean::engine::planetRun {

enum class SurfaceLandingLockReason : std::uint8_t {
    None = 0U,
    PlanetUnavailable = 1U,
    DeepTimeGenerationIncomplete = 2U,
};

struct SurfaceLandingAvailability {
    bool unlocked = false;
    SurfaceLandingLockReason lockReason = SurfaceLandingLockReason::PlanetUnavailable;
    std::uint64_t currentStep = 0U;
    std::uint64_t finalStepCount = 0U;
    double completionFraction = 0.0;

    [[nodiscard]] bool operator==(const SurfaceLandingAvailability&) const noexcept = default;
};

} // namespace derivean::engine::planetRun
