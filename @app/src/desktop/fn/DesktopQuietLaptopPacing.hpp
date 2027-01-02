#pragma once

#include "desktop/constant/DesktopFramePacingConstants.hpp"
#include "desktop/schema/DesktopPowerSupplyState.hpp"
#include "desktop/schema/DesktopQuietPacingInput.hpp"
#include "desktop/schema/DesktopQuietPacingPlan.hpp"
#include "device/fn/SwapchainPresentModeNegotiation.hpp"

#include <SDL3/SDL_power.h>
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::application {

[[nodiscard]] constexpr DesktopPowerSupplyState classifySdlPowerState(SDL_PowerState sdlPowerState) noexcept {
    switch (sdlPowerState) {
    case SDL_POWERSTATE_ON_BATTERY:
        return DesktopPowerSupplyState::OnBattery;
    case SDL_POWERSTATE_NO_BATTERY:
    case SDL_POWERSTATE_CHARGING:
    case SDL_POWERSTATE_CHARGED:
        return DesktopPowerSupplyState::PluggedIn;
    case SDL_POWERSTATE_UNKNOWN:
    case SDL_POWERSTATE_ERROR:
        return DesktopPowerSupplyState::Unknown;
    }
    return DesktopPowerSupplyState::Unknown;
}

// Queries current AC/battery power supply status via public SDL3 API (SDL_GetPowerInfo; docs/credits.md).
[[nodiscard]] inline DesktopPowerStatus queryDesktopPowerStatus() noexcept {
    int remainingSeconds = -1;
    int remainingPercent = -1;
    const SDL_PowerState rawState = SDL_GetPowerInfo(&remainingSeconds, &remainingPercent);
    return DesktopPowerStatus{
        .supplyState = classifySdlPowerState(rawState),
        .remainingBatteryPercent = remainingPercent,
        .remainingBatterySeconds = remainingSeconds,
    };
}

[[nodiscard]] inline double sanitizeDisplayRefreshRateHertz(double refreshRateHertz) noexcept {
    if (!std::isfinite(refreshRateHertz) || refreshRateHertz < render::device::minimumValidDisplayRefreshRateHertz ||
        refreshRateHertz > render::device::maximumValidDisplayRefreshRateHertz) {
        return render::device::defaultDisplayRefreshRateHertz;
    }
    return refreshRateHertz;
}

[[nodiscard]] inline std::uint64_t frameIntervalNanosecondsFromHertz(double targetFrameRateHertz) noexcept {
    if (!std::isfinite(targetFrameRateHertz) || targetFrameRateHertz <= 0.0) {
        return 0ULL;
    }
    const double nanosecondsDouble = std::round(1.0e9 / targetFrameRateHertz);
    return nanosecondsDouble > 0.0 ? static_cast<std::uint64_t>(nanosecondsDouble) : 0ULL;
}

[[nodiscard]] inline bool requiresPrecisionSoftwarePacing(SDL_GPUPresentMode presentMode,
                                                          double activeTargetFrameRateHertz,
                                                          double safeDisplayRefreshHertz) noexcept {
    if (activeTargetFrameRateHertz <= 0.0) {
        return false;
    }
    if (presentMode != SDL_GPU_PRESENTMODE_VSYNC) {
        return true;
    }
    return activeTargetFrameRateHertz < (safeDisplayRefreshHertz - hardwareVsyncRefreshMatchToleranceHertz);
}

[[nodiscard]] inline double computeUnthrottledActiveTargetHertz(render::device::FramePacingPolicy policy,
                                                                render::device::QuietLaptopModeSetting quietSetting,
                                                                SDL_GPUPresentMode presentMode,
                                                                double safeDisplayRefreshHertz,
                                                                DesktopPowerSupplyState powerSupplyState,
                                                                bool& batteryOrQuietCappedOut) noexcept {
    using render::device::FramePacingPolicy;
    using render::device::QuietLaptopModeSetting;

    batteryOrQuietCappedOut = false;
    double targetHertz = safeDisplayRefreshHertz;
    switch (policy) {
    case FramePacingPolicy::AdaptiveDisplayRefresh:
        targetHertz = safeDisplayRefreshHertz;
        break;
    case FramePacingPolicy::LowLatencyCap60:
        targetHertz = (presentMode == SDL_GPU_PRESENTMODE_VSYNC)
                          ? std::min(safeDisplayRefreshHertz, lowLatencyCapSixtyHertz)
                          : lowLatencyCapSixtyHertz;
        break;
    case FramePacingPolicy::LowLatencyCap120:
        targetHertz = (presentMode == SDL_GPU_PRESENTMODE_VSYNC)
                          ? std::min(safeDisplayRefreshHertz, lowLatencyCapOneHundredTwentyHertz)
                          : lowLatencyCapOneHundredTwentyHertz;
        break;
    case FramePacingPolicy::QuietLaptop:
        targetHertz = std::min(safeDisplayRefreshHertz, quietLaptopBatteryCapHertz);
        batteryOrQuietCappedOut = true;
        break;
    }

    if (quietSetting == QuietLaptopModeSetting::Enabled) {
        targetHertz = std::min(targetHertz, quietLaptopBatteryCapHertz);
        batteryOrQuietCappedOut = true;
    } else if (quietSetting == QuietLaptopModeSetting::Automatic &&
               powerSupplyState == DesktopPowerSupplyState::OnBattery &&
               policy == FramePacingPolicy::AdaptiveDisplayRefresh) {
        targetHertz = std::min(targetHertz, quietLaptopBatteryCapHertz);
        batteryOrQuietCappedOut = true;
    }
    return targetHertz;
}

// Evaluates the active target frame rate, quiet throttling state, and wait strategy from live window, modal,
// interactive input wake, display refresh, and battery/AC state.
[[nodiscard]] inline DesktopQuietPacingPlan evaluateDesktopQuietPacing(const DesktopQuietPacingInput& input) noexcept {
    using render::device::FramePacingPolicy;
    using render::device::QuietLaptopModeSetting;
    using render::device::QuietThrottleState;

    const double safeDisplayRefreshHertz = sanitizeDisplayRefreshRateHertz(input.detectedDisplayRefreshHertz);
    bool batteryOrQuietCapped = false;
    const double unthrottledActiveTargetHertz =
        computeUnthrottledActiveTargetHertz(input.policy, input.quietLaptopModeSetting, input.presentMode,
                                            safeDisplayRefreshHertz, input.powerSupplyState, batteryOrQuietCapped);
    const bool quietThrottleEnabled = input.quietLaptopModeSetting != QuietLaptopModeSetting::Disabled ||
                                      input.policy == FramePacingPolicy::QuietLaptop;

    DesktopQuietPacingPlan plan{};
    plan.unthrottledActiveTargetHertz = unthrottledActiveTargetHertz;

    if (input.windowMinimizedOrHidden) {
        plan.throttleState = QuietThrottleState::MinimizedSuspended;
        plan.activeTargetFrameRateHertz = 0.0;
        plan.targetFrameIntervalNanoseconds = 0ULL;
        plan.idleWaitTimeoutMilliseconds =
            input.mcpConnected ? mcpMaximumEventWaitMilliseconds : minimizedEventWaitMilliseconds;
        plan.suspendGpuDrawing = true;
        plan.quietLaptopModeActive = true;
        plan.useEventDrivenThrottleWait = true;
        return plan;
    }

    if (quietThrottleEnabled && (!input.windowFocused || input.windowOccluded)) {
        const double unfocusedTargetHertz = std::min(unthrottledActiveTargetHertz, quietUnfocusedTargetHertz);
        const std::uint64_t intervalNanoseconds = frameIntervalNanosecondsFromHertz(unfocusedTargetHertz);
        const int intervalMilliseconds = std::max(1, static_cast<int>(intervalNanoseconds / 1'000'000ULL));
        plan.throttleState = QuietThrottleState::UnfocusedQuiet;
        plan.activeTargetFrameRateHertz = unfocusedTargetHertz;
        plan.targetFrameIntervalNanoseconds = intervalNanoseconds;
        plan.idleWaitTimeoutMilliseconds =
            input.mcpConnected ? std::min(mcpMaximumEventWaitMilliseconds, intervalMilliseconds) : intervalMilliseconds;
        plan.quietLaptopModeActive = true;
        plan.useEventDrivenThrottleWait = true;
        return plan;
    }

    if (quietThrottleEnabled && input.modalOrMenuOpen && !input.interactiveInputRecentlyReceived) {
        const double modalTargetHertz = std::min(unthrottledActiveTargetHertz, quietModalTargetHertz);
        const std::uint64_t intervalNanoseconds = frameIntervalNanosecondsFromHertz(modalTargetHertz);
        const int intervalMilliseconds = std::max(1, static_cast<int>(intervalNanoseconds / 1'000'000ULL));
        plan.throttleState = QuietThrottleState::ModalQuiet;
        plan.activeTargetFrameRateHertz = modalTargetHertz;
        plan.targetFrameIntervalNanoseconds = intervalNanoseconds;
        plan.idleWaitTimeoutMilliseconds =
            input.mcpConnected ? std::min(mcpMaximumEventWaitMilliseconds, intervalMilliseconds) : intervalMilliseconds;
        plan.quietLaptopModeActive = true;
        plan.useEventDrivenThrottleWait = true;
        return plan;
    }

    plan.activeTargetFrameRateHertz = unthrottledActiveTargetHertz;
    plan.targetFrameIntervalNanoseconds = frameIntervalNanosecondsFromHertz(unthrottledActiveTargetHertz);
    plan.usePrecisionSoftwarePacer =
        requiresPrecisionSoftwarePacing(input.presentMode, unthrottledActiveTargetHertz, safeDisplayRefreshHertz);
    plan.hardwareVsyncNativePacing =
        (input.presentMode == SDL_GPU_PRESENTMODE_VSYNC) && !plan.usePrecisionSoftwarePacer;
    plan.idleWaitTimeoutMilliseconds =
        input.mcpConnected ? mcpMaximumEventWaitMilliseconds : defaultIdleEventWaitMilliseconds;

    if (quietThrottleEnabled && input.modalOrMenuOpen && input.interactiveInputRecentlyReceived) {
        plan.throttleState = QuietThrottleState::InstantInputWake;
        plan.quietLaptopModeActive = batteryOrQuietCapped;
    } else if (batteryOrQuietCapped) {
        plan.throttleState = QuietThrottleState::BatteryCapped;
        plan.quietLaptopModeActive = true;
    } else {
        plan.throttleState = QuietThrottleState::Active;
        plan.quietLaptopModeActive = false;
    }
    return plan;
}

} // namespace derivean::application
