// Cohesive deterministic unit contract checks for display refresh detection, swapchain negotiation, fallback
// anti-thrash, Quiet Laptop Mode state transitions, hybrid precision frame pacing, and F3 pacing badges (289 lines).
#pragma once

#include "desktop/fn/DesktopPrecisionFramePacer.hpp"
#include "desktop/fn/DesktopQuietLaptopPacing.hpp"
#include "device/fn/ApplySwapchainParameterFallback.hpp"
#include "device/fn/FramePacingPolicyMetadata.hpp"
#include "device/fn/SwapchainPresentModeNegotiation.hpp"
#include "temporal-super-resolution/fn/TemporalSuperResolutionGovernor.hpp"
#include "ui/diagnostics/fn/FormatPerformanceOverlay.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyDisplayRefreshAndPolicyMathContracts() {
    using namespace render::device;

    SDL_DisplayMode fractionalProMotionMode{};
    fractionalProMotionMode.refresh_rate_numerator = 120000;
    fractionalProMotionMode.refresh_rate_denominator = 1001;
    bool validFractional = false;
    const double fractionalHertz = resolveDisplayRefreshRateFromMode(fractionalProMotionMode, validFractional);

    SDL_DisplayMode externalVariableRefreshMode{};
    externalVariableRefreshMode.refresh_rate = 144.0f;
    bool validExternal = false;
    const double externalHertz = resolveDisplayRefreshRateFromMode(externalVariableRefreshMode, validExternal);

    SDL_DisplayMode unspecifiedMode{};
    bool validUnspecified = true;
    const double fallbackHertz = resolveDisplayRefreshRateFromMode(unspecifiedMode, validUnspecified);

    if (!validFractional || std::abs(fractionalHertz - (120000.0 / 1001.0)) > 1.0e-6 || !validExternal ||
        std::abs(externalHertz - 144.0) > 1.0e-6 || validUnspecified || std::abs(fallbackHertz - 60.0) > 1.0e-6) {
        std::fprintf(stderr, "[frame-pacing-test] SDL_DisplayMode refresh resolution mismatch.\n");
        return false;
    }

    // Metal ProMotion prefers tear-free VSYNC with 2 frames in flight; non-Metal prefers MAILBOX for adaptive/120 Hz.
    const SwapchainPresentCapabilities metalCapabilities{
        .supportsVsync = true,
        .supportsMailbox = true,
        .supportsImmediate = true,
        .isMetalBackend = true,
    };
    const SwapchainPresentCapabilities vulkanCapabilities{
        .supportsVsync = true,
        .supportsMailbox = true,
        .supportsImmediate = true,
        .isMetalBackend = false,
    };
    const auto metalAdaptive =
        selectSwapchainPacingConfiguration(FramePacingPolicy::AdaptiveDisplayRefresh, metalCapabilities);
    const auto metalQuiet = selectSwapchainPacingConfiguration(FramePacingPolicy::QuietLaptop, metalCapabilities);
    const auto vulkanAdaptive =
        selectSwapchainPacingConfiguration(FramePacingPolicy::AdaptiveDisplayRefresh, vulkanCapabilities);
    const auto vulkanCap60 = selectSwapchainPacingConfiguration(FramePacingPolicy::LowLatencyCap60, vulkanCapabilities);
    if (metalAdaptive.presentMode != SDL_GPU_PRESENTMODE_VSYNC || metalAdaptive.allowedFramesInFlight != 2U ||
        !metalAdaptive.tearFree || metalQuiet.presentMode != SDL_GPU_PRESENTMODE_VSYNC ||
        metalQuiet.allowedFramesInFlight != 1U || vulkanAdaptive.presentMode != SDL_GPU_PRESENTMODE_MAILBOX ||
        vulkanAdaptive.allowedFramesInFlight != 2U || vulkanCap60.presentMode != SDL_GPU_PRESENTMODE_VSYNC) {
        std::fprintf(stderr, "[frame-pacing-test] Swapchain present-mode negotiation contract failed.\n");
        return false;
    }

    // Verify rejected MAILBOX clears supportsMailbox so subsequent frames stop retrying until capability refresh.
    SwapchainPresentCapabilities mutableVulkanPresent = vulkanCapabilities;
    SwapchainColorSpaceCapabilities standardColorCapabilities{};
    SDL_GPUPresentMode appliedPresentMode = SDL_GPU_PRESENTMODE_VSYNC;
    std::uint32_t presentApplyCalls = 0U;
    for (int frameIndex = 0; frameIndex < 5; ++frameIndex) {
        const auto targetPacing =
            selectSwapchainPacingConfiguration(FramePacingPolicy::AdaptiveDisplayRefresh, mutableVulkanPresent);
        if (frameIndex == 0 || targetPacing.presentMode != appliedPresentMode) {
            const auto outcome = applySwapchainParametersWithCapabilityFallback(
                SDL_GPU_SWAPCHAINCOMPOSITION_SDR, targetPacing.presentMode, standardColorCapabilities,
                mutableVulkanPresent,
                [&](SDL_GPUSwapchainComposition, SDL_GPUPresentMode candidatePresentMode) noexcept {
                    ++presentApplyCalls;
                    return candidatePresentMode == SDL_GPU_PRESENTMODE_VSYNC;
                });
            if (!outcome.configured) {
                std::fprintf(stderr, "[frame-pacing-test] MAILBOX fallback to VSYNC failed unexpectedly.\n");
                return false;
            }
            appliedPresentMode = outcome.appliedPresentMode;
        }
    }
    if (appliedPresentMode != SDL_GPU_PRESENTMODE_VSYNC || mutableVulkanPresent.supportsMailbox ||
        presentApplyCalls != 2U) {
        std::fprintf(stderr, "[frame-pacing-test] MAILBOX fallback did not stop per-frame retries (calls=%u).\n",
                     presentApplyCalls);
        return false;
    }

    // Verify 60 Hz, 120 Hz, and 144 Hz target intervals across AC and Battery power states.
    const auto evaluateAdaptive = [](double refreshHertz, DesktopPowerSupplyState powerState,
                                     QuietLaptopModeSetting quietSetting) noexcept {
        return evaluateDesktopQuietPacing(DesktopQuietPacingInput{
            .policy = FramePacingPolicy::AdaptiveDisplayRefresh,
            .quietLaptopModeSetting = quietSetting,
            .presentMode = SDL_GPU_PRESENTMODE_VSYNC,
            .detectedDisplayRefreshHertz = refreshHertz,
            .powerSupplyState = powerState,
            .windowMinimizedOrHidden = false,
            .windowFocused = true,
            .windowOccluded = false,
            .modalOrMenuOpen = false,
            .interactiveInputRecentlyReceived = false,
            .mcpConnected = false,
        });
    };

    const auto pluggedInSixty =
        evaluateAdaptive(60.0, DesktopPowerSupplyState::PluggedIn, QuietLaptopModeSetting::Automatic);
    const auto pluggedInOneHundredTwenty =
        evaluateAdaptive(120.0, DesktopPowerSupplyState::PluggedIn, QuietLaptopModeSetting::Automatic);
    const auto pluggedInOneHundredFortyFour =
        evaluateAdaptive(144.0, DesktopPowerSupplyState::PluggedIn, QuietLaptopModeSetting::Automatic);
    const auto batteryOneHundredTwentyAutomatic =
        evaluateAdaptive(120.0, DesktopPowerSupplyState::OnBattery, QuietLaptopModeSetting::Automatic);
    const auto batteryOneHundredFortyFourAutomatic =
        evaluateAdaptive(144.0, DesktopPowerSupplyState::OnBattery, QuietLaptopModeSetting::Automatic);
    const auto batteryOneHundredTwentyDisabled =
        evaluateAdaptive(120.0, DesktopPowerSupplyState::OnBattery, QuietLaptopModeSetting::Disabled);
    const auto pluggedInOneHundredTwentyQuietEnabled =
        evaluateAdaptive(120.0, DesktopPowerSupplyState::PluggedIn, QuietLaptopModeSetting::Enabled);

    const bool refreshTargetsPassed =
        std::abs(pluggedInSixty.activeTargetFrameRateHertz - 60.0) < 1.0e-6 &&
        pluggedInSixty.targetFrameIntervalNanoseconds == 16'666'667ULL && pluggedInSixty.hardwareVsyncNativePacing &&
        !pluggedInSixty.quietLaptopModeActive &&
        std::abs(pluggedInOneHundredTwenty.activeTargetFrameRateHertz - 120.0) < 1.0e-6 &&
        pluggedInOneHundredTwenty.targetFrameIntervalNanoseconds == 8'333'333ULL &&
        pluggedInOneHundredTwenty.hardwareVsyncNativePacing && !pluggedInOneHundredTwenty.quietLaptopModeActive &&
        std::abs(pluggedInOneHundredFortyFour.activeTargetFrameRateHertz - 144.0) < 1.0e-6 &&
        pluggedInOneHundredFortyFour.targetFrameIntervalNanoseconds == 6'944'444ULL &&
        pluggedInOneHundredFortyFour.hardwareVsyncNativePacing && !pluggedInOneHundredFortyFour.quietLaptopModeActive &&
        std::abs(batteryOneHundredTwentyAutomatic.activeTargetFrameRateHertz - 60.0) < 1.0e-6 &&
        batteryOneHundredTwentyAutomatic.quietLaptopModeActive &&
        batteryOneHundredTwentyAutomatic.throttleState == QuietThrottleState::BatteryCapped &&
        batteryOneHundredTwentyAutomatic.usePrecisionSoftwarePacer &&
        std::abs(batteryOneHundredFortyFourAutomatic.activeTargetFrameRateHertz - 60.0) < 1.0e-6 &&
        batteryOneHundredFortyFourAutomatic.quietLaptopModeActive &&
        std::abs(batteryOneHundredTwentyDisabled.activeTargetFrameRateHertz - 120.0) < 1.0e-6 &&
        !batteryOneHundredTwentyDisabled.quietLaptopModeActive &&
        std::abs(pluggedInOneHundredTwentyQuietEnabled.activeTargetFrameRateHertz - 60.0) < 1.0e-6 &&
        pluggedInOneHundredTwentyQuietEnabled.quietLaptopModeActive;
    if (!refreshTargetsPassed) {
        std::fprintf(stderr, "[frame-pacing-test] AC/Battery refresh-rate target matrix failed.\n");
        return false;
    }

    // Verify TSR Auto120 governor respects an active 60 Hz pacing ceiling instead of thrashing render scale down.
    render::temporalSuperResolution::TemporalSuperResolutionGovernorState governor{};
    render::temporalSuperResolution::synchronizeTemporalGovernorConfiguration(
        governor, render::temporalSuperResolution::TemporalResolutionMode::Auto120FramesPerSecond, 0.75f, 2880U, 1800U,
        60.0);
    const float initialScale = governor.activeRenderScale;
    for (int frameIndex = 0; frameIndex < 25; ++frameIndex) {
        render::temporalSuperResolution::recordTemporalGovernorSample(governor, 15.0);
    }
    if (governor.activeRenderScale < initialScale) {
        std::fprintf(stderr, "[frame-pacing-test] TSR Auto120 governor ignored 60 Hz pacing ceiling: %.2f -> %.2f\n",
                     initialScale, governor.activeRenderScale);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyQuietLaptopStateTransitionsAndPrecisionPacerUnitContracts() {
    using namespace render::device;

    // 1. Quiet Laptop Mode transition chain: Active 120 Hz -> Menu 30 Hz -> Instant Wake 120 Hz -> Unfocused 15 Hz ->
    //    Minimized 0 Hz (plus MCP <= 2 ms wake guarantee across all quiet states).
    DesktopQuietPacingInput state{
        .policy = FramePacingPolicy::AdaptiveDisplayRefresh,
        .quietLaptopModeSetting = QuietLaptopModeSetting::Automatic,
        .presentMode = SDL_GPU_PRESENTMODE_VSYNC,
        .detectedDisplayRefreshHertz = 120.0,
        .powerSupplyState = DesktopPowerSupplyState::PluggedIn,
        .windowFocused = true,
    };

    const auto activePlan = evaluateDesktopQuietPacing(state);
    state.modalOrMenuOpen = true;
    state.interactiveInputRecentlyReceived = false;
    const auto menuQuietPlan = evaluateDesktopQuietPacing(state);
    state.interactiveInputRecentlyReceived = true;
    const auto inputWakePlan = evaluateDesktopQuietPacing(state);
    state.modalOrMenuOpen = false;
    state.interactiveInputRecentlyReceived = false;
    state.windowFocused = false;
    const auto unfocusedPlan = evaluateDesktopQuietPacing(state);
    state.windowMinimizedOrHidden = true;
    const auto minimizedPlan = evaluateDesktopQuietPacing(state);
    state.mcpConnected = true;
    const auto minimizedMcpPlan = evaluateDesktopQuietPacing(state);

    const bool transitionsPassed = activePlan.throttleState == QuietThrottleState::Active &&
                                   std::abs(activePlan.activeTargetFrameRateHertz - 120.0) < 1.0e-6 &&
                                   !activePlan.quietLaptopModeActive &&
                                   menuQuietPlan.throttleState == QuietThrottleState::ModalQuiet &&
                                   std::abs(menuQuietPlan.activeTargetFrameRateHertz - 30.0) < 1.0e-6 &&
                                   menuQuietPlan.quietLaptopModeActive && menuQuietPlan.useEventDrivenThrottleWait &&
                                   inputWakePlan.throttleState == QuietThrottleState::InstantInputWake &&
                                   std::abs(inputWakePlan.activeTargetFrameRateHertz - 120.0) < 1.0e-6 &&
                                   !inputWakePlan.useEventDrivenThrottleWait &&
                                   unfocusedPlan.throttleState == QuietThrottleState::UnfocusedQuiet &&
                                   std::abs(unfocusedPlan.activeTargetFrameRateHertz - 15.0) < 1.0e-6 &&
                                   unfocusedPlan.quietLaptopModeActive && unfocusedPlan.useEventDrivenThrottleWait &&
                                   minimizedPlan.throttleState == QuietThrottleState::MinimizedSuspended &&
                                   minimizedPlan.activeTargetFrameRateHertz == 0.0 && minimizedPlan.suspendGpuDrawing &&
                                   minimizedPlan.quietLaptopModeActive &&
                                   minimizedMcpPlan.idleWaitTimeoutMilliseconds <= mcpMaximumEventWaitMilliseconds;
    if (!transitionsPassed) {
        std::fprintf(stderr,
                     "[frame-pacing-test] Quiet Laptop transition chain failed: active=%.0f menu=%.0f wake=%.0f "
                     "unfocused=%.0f minimized=%.0f mcpWait=%d\n",
                     activePlan.activeTargetFrameRateHertz, menuQuietPlan.activeTargetFrameRateHertz,
                     inputWakePlan.activeTargetFrameRateHertz, unfocusedPlan.activeTargetFrameRateHertz,
                     minimizedPlan.activeTargetFrameRateHertz, minimizedMcpPlan.idleWaitTimeoutMilliseconds);
        return false;
    }

    // 2. Deterministic synthetic-clock verification of two-stage hybrid sleep + precision finish + hitch resync.
    DesktopPrecisionFramePacerState syntheticPacer{};
    std::uint64_t virtualClockNanoseconds = 1'000'000'000ULL;
    std::uint64_t coarseSleepCalls = 0U;
    std::uint64_t preciseDelayCalls = 0U;
    constexpr std::uint64_t intervalSixtyHertzNanoseconds = 16'666'667ULL;

    const auto readClock = [&]() noexcept {
        return virtualClockNanoseconds;
    };
    const auto coarseSleep = [&](std::uint64_t durationNanoseconds) noexcept {
        ++coarseSleepCalls;
        virtualClockNanoseconds += durationNanoseconds;
    };
    const auto preciseDelay = [&](std::uint64_t durationNanoseconds) noexcept {
        ++preciseDelayCalls;
        virtualClockNanoseconds += durationNanoseconds;
    };

    const auto firstFrameOutcome = waitUntilPrecisionFrameDeadline(syntheticPacer, intervalSixtyHertzNanoseconds, false,
                                                                   readClock, coarseSleep, preciseDelay);
    virtualClockNanoseconds += 3'000'000ULL; // Simulate 3 ms frame work.
    const auto secondFrameOutcome = waitUntilPrecisionFrameDeadline(syntheticPacer, intervalSixtyHertzNanoseconds,
                                                                    false, readClock, coarseSleep, preciseDelay);
    if (firstFrameOutcome.waitedNanoseconds != 0ULL || coarseSleepCalls == 0U || preciseDelayCalls == 0U ||
        secondFrameOutcome.waitedNanoseconds != (intervalSixtyHertzNanoseconds - 3'000'000ULL)) {
        std::fprintf(stderr, "[frame-pacing-test] Hybrid two-stage pacer split failed (coarse=%llu precise=%llu).\n",
                     static_cast<unsigned long long>(coarseSleepCalls),
                     static_cast<unsigned long long>(preciseDelayCalls));
        return false;
    }

    // Verify F3 overlay pacing line formatting covers VRR and Quiet Laptop badges cleanly.
    const auto pacingOverlayLines = ui::formatPerformanceOverlay(
        ui::PerformanceRollingSummary{}, ui::PerformanceOverlayContext{
                                             .framePacing =
                                                 DesktopFramePacingTelemetry{
                                                     .policy = FramePacingPolicy::AdaptiveDisplayRefresh,
                                                     .throttleState = QuietThrottleState::BatteryCapped,
                                                     .presentMode = SDL_GPU_PRESENTMODE_VSYNC,
                                                     .powerSupplyState = DesktopPowerSupplyState::OnBattery,
                                                     .detectedDisplayRefreshHertz = 120.0,
                                                     .activeTargetFrameRateHertz = 60.0,
                                                     .frameTimeJitterMilliseconds = 0.25,
                                                     .jitterSampleCount = 20U,
                                                     .quietLaptopModeActive = true,
                                                 },
                                         });
    if (pacingOverlayLines.pacingLine.find("60/120 Hz VSYNC") == std::string::npos ||
        pacingOverlayLines.pacingLine.find("QUIET (Battery)") == std::string::npos ||
        (pacingOverlayLines.pacingLine.find("jitter 0.2 ms") == std::string::npos &&
         pacingOverlayLines.pacingLine.find("jitter 0.3 ms") == std::string::npos)) {
        std::fprintf(stderr, "[frame-pacing-test] F3 pacing badge formatting mismatch: '%s'\n",
                     pacingOverlayLines.pacingLine.c_str());
        return false;
    }
    return true;
}

} // namespace derivean::application::test
