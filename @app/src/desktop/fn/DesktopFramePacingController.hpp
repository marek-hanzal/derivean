#pragma once

#include "desktop/constant/DesktopFramePacingConstants.hpp"
#include "desktop/fn/DesktopPrecisionFramePacer.hpp"
#include "desktop/fn/DesktopQuietLaptopPacing.hpp"
#include "desktop/fn/HandleDesktopEvents.hpp"
#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingControllerState.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_video.h>
#include <algorithm>
#include <cstdint>

namespace derivean::application {

[[nodiscard]] inline DesktopFramePacingTelemetry buildDesktopFramePacingTelemetry(
    const render::device::GraphicsDevice& graphicsDevice, const DesktopScene& scene,
    const DesktopFramePacingControllerState& controllerState, const DesktopQuietPacingPlan& plan) noexcept {
    const auto displayMetrics = graphicsDevice.displayRefreshMetrics();
    const auto swapchainConfiguration = graphicsDevice.swapchainPacingConfiguration();
    const auto& jitter = controllerState.precisionPacer.jitterRingBuffer;
    return DesktopFramePacingTelemetry{
        .policy = scene.planet.framePacingPolicy(),
        .quietLaptopModeSetting = scene.planet.quietLaptopModeSetting(),
        .throttleState = plan.throttleState,
        .presentMode = swapchainConfiguration.presentMode,
        .allowedFramesInFlight = swapchainConfiguration.allowedFramesInFlight,
        .powerSupplyState = controllerState.powerStatus.supplyState,
        .detectedDisplayRefreshHertz = displayMetrics.refreshRateHertz,
        .activeTargetFrameRateHertz = plan.activeTargetFrameRateHertz,
        .frameTimeJitterMilliseconds = jitter.ninetyNinthPercentileJitterMilliseconds,
        .ninetyFifthPercentileJitterMilliseconds = jitter.ninetyFifthPercentileJitterMilliseconds,
        .ninetyNinthPercentileJitterMilliseconds = jitter.ninetyNinthPercentileJitterMilliseconds,
        .jitterSampleCount = static_cast<std::uint32_t>(jitter.sampleCount),
        .displayRefreshDetectedFromOperatingSystem = displayMetrics.detectedFromOperatingSystem,
        .quietLaptopModeActive = plan.quietLaptopModeActive,
        .hardwareVsyncNativePacing = plan.hardwareVsyncNativePacing,
    };
}

inline void publishDesktopFramePacingTelemetry(DesktopScene& scene, ui::DiagnosticHud* desktop,
                                               const DesktopFramePacingTelemetry& telemetry,
                                               double unthrottledActiveTargetFrameRateHertz) noexcept {
    scene.framePacingTelemetry = telemetry;
    scene.unthrottledActiveTargetFrameRateHertz = unthrottledActiveTargetFrameRateHertz;
    scene.planet.updateDesktopFramePacingTelemetry(telemetry);
    if (desktop != nullptr) {
        desktop->setFramePacingTelemetry(telemetry);
    }
}

[[nodiscard]] inline DesktopDisplayOutputTelemetry buildDesktopDisplayOutputTelemetry(
    const render::device::GraphicsDevice& graphicsDevice, const DesktopScene& scene) noexcept {
    const auto colorSpaceConfiguration = graphicsDevice.swapchainColorSpaceConfiguration();
    const auto colorSpaceCapabilities = graphicsDevice.swapchainColorSpaceCapabilities();
    return DesktopDisplayOutputTelemetry{
        .preference = scene.planet.highDynamicRangePreference(),
        .activeOutputMode = colorSpaceConfiguration.activeOutputMode,
        .swapchainComposition = colorSpaceConfiguration.swapchainComposition,
        .swapchainTextureFormat = colorSpaceConfiguration.swapchainTextureFormat,
        .displayHdrHeadroom = colorSpaceConfiguration.displayHdrHeadroom,
        .sdrPaperWhiteNits = colorSpaceConfiguration.sdrPaperWhiteNits,
        .displayPeakLuminanceNits = colorSpaceConfiguration.displayPeakLuminanceNits,
        .displayHdrCapable = colorSpaceConfiguration.displayHdrCapable,
        .supportsHdrExtendedLinear = colorSpaceCapabilities.supportsHdrExtendedLinear,
        .supportsHdr10St2084 = colorSpaceCapabilities.supportsHdr10St2084,
    };
}

inline void publishDesktopDisplayOutputTelemetry(DesktopScene& scene, ui::DiagnosticHud* desktop,
                                                 const DesktopDisplayOutputTelemetry& telemetry) noexcept {
    scene.displayOutputTelemetry = telemetry;
    scene.planet.updateDesktopDisplayOutputTelemetry(telemetry);
    if (desktop != nullptr) {
        desktop->setDisplayOutputTelemetry(telemetry);
    }
}

// Synchronizes live display refresh queries, swapchain present-mode & HDR color-space negotiation, battery/AC polling,
// Quiet Laptop Mode state transitions, and instant input wake on each desktop loop iteration.
[[nodiscard]] inline DesktopQuietPacingPlan synchronizeDesktopFramePacing(
    DesktopFramePacingControllerState& controllerState, render::device::GraphicsDevice& graphicsDevice,
    SDL_Window* window, DesktopScene& scene, ui::DiagnosticHud& desktop, const DesktopEventDrainSummary& eventSummary,
    std::uint64_t nowNanoseconds, bool mcpConnected) noexcept {
    if (eventSummary.displayChanged) {
        static_cast<void>(graphicsDevice.refreshDisplayMetrics());
        static_cast<void>(graphicsDevice.refreshDisplayColorSpace());
    }
    static_cast<void>(graphicsDevice.configureSwapchainPacing(scene.planet.framePacingPolicy()));
    static_cast<void>(graphicsDevice.configureSwapchainColorSpace(scene.planet.highDynamicRangePreference()));

    if (!controllerState.hasPowerPoll || nowNanoseconds < controllerState.lastPowerPollNanoseconds ||
        (nowNanoseconds - controllerState.lastPowerPollNanoseconds) >= powerSupplyPollIntervalNanoseconds) {
        controllerState.powerStatus = queryDesktopPowerStatus();
        controllerState.lastPowerPollNanoseconds = nowNanoseconds;
        controllerState.hasPowerPoll = true;
    }

    if (eventSummary.receivedInteractiveInput) {
        controllerState.lastInteractiveInputNanoseconds = nowNanoseconds;
        controllerState.hasInteractiveInput = true;
        controllerState.hasQuietDrawDeadline = false;
    }

    const bool interactiveInputRecentlyReceived =
        controllerState.hasInteractiveInput && nowNanoseconds >= controllerState.lastInteractiveInputNanoseconds &&
        (nowNanoseconds - controllerState.lastInteractiveInputNanoseconds) < quietInputWakeHoldNanoseconds;

    const SDL_WindowFlags windowFlags = window != nullptr ? SDL_GetWindowFlags(window) : 0U;
    const bool windowMinimizedOrHidden = (windowFlags & (SDL_WINDOW_MINIMIZED | SDL_WINDOW_HIDDEN)) != 0U;
    const bool windowFocused = (windowFlags & SDL_WINDOW_INPUT_FOCUS) != 0U;
    const bool windowOccluded = (windowFlags & SDL_WINDOW_OCCLUDED) != 0U;
    const bool modalOrMenuOpen = desktop.hasBlockingModalOpen();

    const DesktopQuietPacingPlan plan = evaluateDesktopQuietPacing(DesktopQuietPacingInput{
        .policy = scene.planet.framePacingPolicy(),
        .quietLaptopModeSetting = scene.planet.quietLaptopModeSetting(),
        .presentMode = graphicsDevice.swapchainPacingConfiguration().presentMode,
        .detectedDisplayRefreshHertz = graphicsDevice.displayRefreshMetrics().refreshRateHertz,
        .powerSupplyState = controllerState.powerStatus.supplyState,
        .windowMinimizedOrHidden = windowMinimizedOrHidden,
        .windowFocused = windowFocused,
        .windowOccluded = windowOccluded,
        .modalOrMenuOpen = modalOrMenuOpen,
        .interactiveInputRecentlyReceived = interactiveInputRecentlyReceived,
        .mcpConnected = mcpConnected,
    });

    if (plan.throttleState != controllerState.previousThrottleState || eventSummary.windowAttentionChanged ||
        eventSummary.displayChanged) {
        resetDesktopPrecisionFramePacerDeadline(controllerState.precisionPacer);
        controllerState.hasQuietDrawDeadline = false;
        controllerState.previousThrottleState = plan.throttleState;
    }

    const DesktopFramePacingTelemetry telemetry =
        buildDesktopFramePacingTelemetry(graphicsDevice, scene, controllerState, plan);
    publishDesktopFramePacingTelemetry(scene, &desktop, telemetry, plan.unthrottledActiveTargetHertz);
    publishDesktopDisplayOutputTelemetry(scene, &desktop, buildDesktopDisplayOutputTelemetry(graphicsDevice, scene));
    return plan;
}

[[nodiscard]] inline bool isQuietDrawDeadlineReady(const DesktopFramePacingControllerState& controllerState,
                                                   std::uint64_t nowNanoseconds,
                                                   int& remainingWaitMillisecondsOut) noexcept {
    remainingWaitMillisecondsOut = 0;
    if (!controllerState.hasQuietDrawDeadline || nowNanoseconds >= controllerState.nextQuietDrawDeadlineNanoseconds) {
        return true;
    }
    const std::uint64_t remainingNanoseconds = controllerState.nextQuietDrawDeadlineNanoseconds - nowNanoseconds;
    remainingWaitMillisecondsOut = std::max(1, static_cast<int>((remainingNanoseconds + 999'999ULL) / 1'000'000ULL));
    return false;
}

inline void recordDesktopPresentedFramePacing(DesktopFramePacingControllerState& controllerState,
                                              const render::device::GraphicsDevice& graphicsDevice, DesktopScene& scene,
                                              ui::DiagnosticHud& desktop, const DesktopQuietPacingPlan& plan,
                                              std::uint64_t presentedNanoseconds) noexcept {
    const double targetIntervalMilliseconds =
        plan.activeTargetFrameRateHertz > 0.0 ? (1000.0 / plan.activeTargetFrameRateHertz) : 0.0;
    const bool accumulateJitterSample = !plan.suspendGpuDrawing && !plan.useEventDrivenThrottleWait;
    recordDesktopPresentedFrameTimestamp(controllerState.precisionPacer, presentedNanoseconds,
                                         targetIntervalMilliseconds, accumulateJitterSample);
    if (plan.useEventDrivenThrottleWait && plan.targetFrameIntervalNanoseconds > 0ULL) {
        controllerState.nextQuietDrawDeadlineNanoseconds = presentedNanoseconds + plan.targetFrameIntervalNanoseconds;
        controllerState.hasQuietDrawDeadline = true;
    } else {
        controllerState.hasQuietDrawDeadline = false;
    }
    const DesktopFramePacingTelemetry telemetry =
        buildDesktopFramePacingTelemetry(graphicsDevice, scene, controllerState, plan);
    publishDesktopFramePacingTelemetry(scene, &desktop, telemetry, plan.unthrottledActiveTargetHertz);
}

} // namespace derivean::application
