#pragma once

#include "device/schema/DisplayRefreshMetrics.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "device/schema/SwapchainPacingConfiguration.hpp"
#include "device/schema/SwapchainPresentCapabilities.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_video.h>
#include <cmath>
#include <cstdint>
#include <string_view>

namespace derivean::render::device {

inline constexpr double defaultDisplayRefreshRateHertz = 60.0;
inline constexpr double minimumValidDisplayRefreshRateHertz = 24.0;
inline constexpr double maximumValidDisplayRefreshRateHertz = 480.0;
inline constexpr double highRefreshRateThresholdHertz = 90.0;
inline constexpr std::uint32_t defaultActiveAllowedFramesInFlight = 2U;
inline constexpr std::uint32_t quietLaptopAllowedFramesInFlight = 1U;

// Extracts an exact finite refresh rate in Hz from an SDL_DisplayMode, preferring fractional numerator/denominator.
[[nodiscard]] inline double resolveDisplayRefreshRateFromMode(const SDL_DisplayMode& displayMode,
                                                              bool& validRefreshOut) noexcept {
    validRefreshOut = false;
    double refreshRateHertz = 0.0;
    if (displayMode.refresh_rate_numerator > 0 && displayMode.refresh_rate_denominator > 0) {
        refreshRateHertz = static_cast<double>(displayMode.refresh_rate_numerator) /
                           static_cast<double>(displayMode.refresh_rate_denominator);
    } else if (displayMode.refresh_rate > 0.0f) {
        refreshRateHertz = static_cast<double>(displayMode.refresh_rate);
    }
    if (std::isfinite(refreshRateHertz) && refreshRateHertz >= minimumValidDisplayRefreshRateHertz &&
        refreshRateHertz <= maximumValidDisplayRefreshRateHertz) {
        validRefreshOut = true;
        return refreshRateHertz;
    }
    return defaultDisplayRefreshRateHertz;
}

// Queries the active display refresh rate hosting the specified window using public SDL3 video APIs
// (SDL_GetDisplayForWindow, SDL_GetCurrentDisplayMode, SDL_GetDesktopDisplayMode; docs/credits.md).
[[nodiscard]] inline DisplayRefreshMetrics queryWindowDisplayRefreshMetrics(SDL_Window* window) noexcept {
    DisplayRefreshMetrics metrics{};
    if (window == nullptr) {
        return metrics;
    }
    SDL_DisplayID displayIdentifier = SDL_GetDisplayForWindow(window);
    if (displayIdentifier == 0U) {
        displayIdentifier = SDL_GetPrimaryDisplay();
    }
    if (displayIdentifier == 0U) {
        return metrics;
    }
    metrics.displayIdentifier = displayIdentifier;
    const SDL_DisplayMode* displayMode = SDL_GetCurrentDisplayMode(displayIdentifier);
    if (displayMode == nullptr) {
        displayMode = SDL_GetDesktopDisplayMode(displayIdentifier);
    }
    if (displayMode == nullptr) {
        return metrics;
    }
    bool validRefresh = false;
    metrics.refreshRateHertz = resolveDisplayRefreshRateFromMode(*displayMode, validRefresh);
    metrics.refreshRateNumerator = displayMode->refresh_rate_numerator;
    metrics.refreshRateDenominator = displayMode->refresh_rate_denominator;
    metrics.detectedFromOperatingSystem = validRefresh;
    metrics.highRefreshRateCapable = validRefresh && (metrics.refreshRateHertz >= highRefreshRateThresholdHertz);
    return metrics;
}

// Queries swapchain presentation mode capabilities via public SDL_GPU APIs (docs/credits.md).
[[nodiscard]] inline SwapchainPresentCapabilities querySwapchainPresentCapabilities(SDL_GPUDevice* gpuDevice,
                                                                                    SDL_Window* window) noexcept {
    SwapchainPresentCapabilities capabilities{};
    if (gpuDevice == nullptr) {
        return capabilities;
    }
    const char* driverName = SDL_GetGPUDeviceDriver(gpuDevice);
    capabilities.isMetalBackend = (driverName != nullptr && std::string_view{driverName} == "metal");
    if (window == nullptr) {
        return capabilities;
    }
    capabilities.supportsVsync = SDL_WindowSupportsGPUPresentMode(gpuDevice, window, SDL_GPU_PRESENTMODE_VSYNC);
    capabilities.supportsMailbox = SDL_WindowSupportsGPUPresentMode(gpuDevice, window, SDL_GPU_PRESENTMODE_MAILBOX);
    capabilities.supportsImmediate = SDL_WindowSupportsGPUPresentMode(gpuDevice, window, SDL_GPU_PRESENTMODE_IMMEDIATE);
    return capabilities;
}

// Selects tear-free VRR/ProMotion swapchain parameters and bounded frames-in-flight depth for the chosen policy.
// On Apple Metal/ProMotion, VSYNC with 2 frames in flight paces natively through CAMetalLayer adaptive refresh.
// On non-Metal backends (Vulkan/D3D12), MAILBOX is preferred when supported for uncapped/high-refresh VRR policies.
[[nodiscard]] constexpr SwapchainPacingConfiguration selectSwapchainPacingConfiguration(
    FramePacingPolicy policy, const SwapchainPresentCapabilities& capabilities) noexcept {
    SwapchainPacingConfiguration configuration{};
    configuration.policy = policy;
    configuration.allowedFramesInFlight = (policy == FramePacingPolicy::QuietLaptop)
                                              ? quietLaptopAllowedFramesInFlight
                                              : defaultActiveAllowedFramesInFlight;

    const bool preferLowLatencyMailbox =
        !capabilities.isMetalBackend && capabilities.supportsMailbox &&
        (policy == FramePacingPolicy::AdaptiveDisplayRefresh || policy == FramePacingPolicy::LowLatencyCap120);
    if (preferLowLatencyMailbox) {
        configuration.presentMode = SDL_GPU_PRESENTMODE_MAILBOX;
    } else {
        configuration.presentMode = SDL_GPU_PRESENTMODE_VSYNC;
    }
    configuration.tearFree = (configuration.presentMode != SDL_GPU_PRESENTMODE_IMMEDIATE);
    return configuration;
}

} // namespace derivean::render::device
