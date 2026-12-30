#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-run/schema/PlanetInitializationMode.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <string>
#include <string_view>

namespace derivean::engine::planetRun {

// Evaluates whether 3D surface landing is unlocked for a planetary run status.
// Invariant:
//   - Requires an active committed snapshot with valid planetary columns and sample time.
//   - SandboxShowcase runs (#597) unlock 3D surface landing immediately upon initialization.
//   - DeepTimeFormation runs unlock strictly once Deep Time reaches the full 4.568 Gyr final world
//     (sampleTime.step >= sampleTime.stepCount > 0, or exact elapsedSeconds >= 4.568 Gyr). Pausing early
//     or lowering status.targetStep below stepCount never unlocks 3D surface landing prematurely.
[[nodiscard]] inline SurfaceLandingAvailability evaluateSurfaceLandingAvailability(const Status& status) noexcept {
    if (status.phase == Phase::empty || !status.snapshot || !status.snapshot->sample ||
        status.snapshot->columns() == nullptr) {
        return SurfaceLandingAvailability{
            .unlocked = false,
            .lockReason = SurfaceLandingLockReason::PlanetUnavailable,
            .currentStep = 0U,
            .finalStepCount = status.configuration.stepCount,
            .completionFraction = 0.0,
        };
    }

    const auto& sampleTime = status.snapshot->sample->time;
    const std::uint64_t finalStepCount =
        sampleTime.stepCount > 0U ? sampleTime.stepCount : status.configuration.stepCount;
    if (status.configuration.initializationMode == PlanetInitializationMode::SandboxShowcase) {
        return SurfaceLandingAvailability{
            .unlocked = true,
            .lockReason = SurfaceLandingLockReason::None,
            .currentStep = sampleTime.step,
            .finalStepCount = finalStepCount,
            .completionFraction = 1.0,
        };
    }

    constexpr std::uint64_t finalGenerationTotalSeconds =
        static_cast<std::uint64_t>(simulation::chronology::planetGenerationYears) *
        static_cast<std::uint64_t>(simulation::chronology::secondsPerJulianYear);
    const bool reachedFinalStep = finalStepCount > 0U && sampleTime.step >= finalStepCount;
    const bool reachedFinalGenerationAge =
        sampleTime.elapsedSeconds >= simulation::time::ExactSeconds{finalGenerationTotalSeconds};
    if (reachedFinalStep || reachedFinalGenerationAge) {
        return SurfaceLandingAvailability{
            .unlocked = true,
            .lockReason = SurfaceLandingLockReason::None,
            .currentStep = sampleTime.step,
            .finalStepCount = finalStepCount,
            .completionFraction = 1.0,
        };
    }

    const double rawFraction =
        finalStepCount > 0U ? (static_cast<double>(sampleTime.step) / static_cast<double>(finalStepCount)) : 0.0;
    return SurfaceLandingAvailability{
        .unlocked = false,
        .lockReason = SurfaceLandingLockReason::DeepTimeGenerationIncomplete,
        .currentStep = sampleTime.step,
        .finalStepCount = finalStepCount,
        .completionFraction = std::clamp(rawFraction, 0.0, 0.999999),
    };
}

[[nodiscard]] constexpr std::string_view surfaceLandingLockReasonKey(SurfaceLandingLockReason reason) noexcept {
    switch (reason) {
    case SurfaceLandingLockReason::None:
        return "none";
    case SurfaceLandingLockReason::PlanetUnavailable:
        return "planetUnavailable";
    case SurfaceLandingLockReason::DeepTimeGenerationIncomplete:
        return "deepTimeGenerationIncomplete";
    }
    return "planetUnavailable";
}

// Quantizes completion progress in tenths of a percent [0, 1000], capping locked states at 999 (99.9%) so the UI
// never rounds an incomplete Deep Time planet up to 100.0%.
[[nodiscard]] inline std::uint32_t surfaceLandingProgressTenthsPercent(
    const SurfaceLandingAvailability& availability) noexcept {
    if (availability.unlocked) {
        return 1000U;
    }
    if (!std::isfinite(availability.completionFraction) || availability.completionFraction <= 0.0) {
        return 0U;
    }
    const double flooredTenths = std::floor(availability.completionFraction * 1000.0);
    return static_cast<std::uint32_t>(std::clamp(flooredTenths, 0.0, 999.0));
}

[[nodiscard]] inline std::string formatSurfaceLandingProgressLabel(const SurfaceLandingAvailability& availability) {
    const std::uint32_t tenthsPercent = surfaceLandingProgressTenthsPercent(availability);
    return std::format("{}.{}%", tenthsPercent / 10U, tenthsPercent % 10U);
}

[[nodiscard]] inline std::string formatSurfaceLandingLockedMessage(const SurfaceLandingAvailability& availability) {
    if (availability.unlocked) {
        return {};
    }
    if (availability.lockReason == SurfaceLandingLockReason::PlanetUnavailable) {
        return "No planet available to land on.";
    }
    return std::format(
        "3D surface landing is locked while the planet is forming ({}/{} steps, {}). Complete Deep Time generation to "
        "4.568 Gyr to unlock 3D landing.",
        availability.currentStep, availability.finalStepCount, formatSurfaceLandingProgressLabel(availability));
}

} // namespace derivean::engine::planetRun
